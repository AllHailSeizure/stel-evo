"""Durable, append-only accepted-step journal for experimental evolution.

No executable code is deserialized. The caller supplies the original physics
callbacks and files on restart. One process may own a journal at a time.
"""
from contextlib import contextmanager
from dataclasses import asdict
import hashlib
from importlib.resources import files
import json
import math
import os
from pathlib import Path
import re
import sys
import tempfile

import numpy as np
import scipy

from .evolution import (EvolutionState, EvolutionTrack, _evolve_progress,
                        make_checkpoint, restore_checkpoint)
from .hydrogen import _capture_source
from .mass_structure import isotope_electron_scattering
from .microphysics import (ConstantOpacity, ElectronScattering, PowerLawOpacity,
                           positive)

_SCHEMA = 1
_ENTRY = re.compile(r"[0-9]{12}\.json")
_HEX = re.compile(r"[0-9a-f]{64}")


def _canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"),
                      ensure_ascii=True, allow_nan=False).encode("ascii")


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _file_sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _solver_identity():
    # Bind installed package source/data, not mutable git metadata or version
    # alone (the development version can be identical across code revisions).
    package = files("stel_evo")
    source = {p.name: _sha(p.read_bytes()) for p in package.iterdir()
              if p.is_file() and p.name.endswith((".py", ".json"))}
    return {"package_sha256": _sha(_canonical(source)),
            "python": list(sys.version_info[:3]), "numpy": np.__version__,
            "scipy": scipy.__version__}


def _identity(configuration_id, boundary, scales, opacity, source_files,
              duration, step, minimum, max_steps, screening, solver_options):
    if not isinstance(configuration_id, str) or not configuration_id.strip():
        raise ValueError("nonempty configuration ID required")
    if source_files is None:
        source_files = {}
    if not isinstance(source_files, dict) or any(
            not isinstance(k, str) or not k.strip() for k in source_files):
        raise ValueError("source_files must map nonempty logical names to paths")
    sources = {k: _file_sha(v) for k, v in source_files.items()}
    if type(opacity) in (ConstantOpacity, ElectronScattering, PowerLawOpacity):
        opacity_id = {"kind": type(opacity).__name__, "parameters": asdict(opacity)}
    elif opacity is isotope_electron_scattering:
        opacity_id = {"kind": "isotope_electron_scattering"}
    else:
        if "opacity" not in sources or not callable(opacity):
            raise ValueError("custom opacity requires a source_files['opacity'] file")
        # The source bytes are checked. The configuration ID remains the
        # caller's attestation of callback parameters/closure/external inputs.
        opacity_id = {"kind": "caller_supplied"}
    opts = {**solver_options,
            "be7_capture": _capture_source(solver_options["be7_capture"])}
    return {"configuration_id": configuration_id, "solver": _solver_identity(),
            "boundary": asdict(boundary), "scales": asdict(scales),
            "opacity": opacity_id, "source_sha256": sources,
            "duration_s": duration, "initial_step_s": step,
            "min_step_s": minimum, "max_steps": max_steps,
            "screening": screening, "options": opts}


@contextmanager
def _locked(directory):
    """Advisory nonblocking OS lock, released even on process termination."""
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / ".lock").open("a+b") as handle:
        handle.seek(0)
        try:
            if os.name == "nt":
                import msvcrt
                msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            raise OSError("evolution checkpoint directory is locked") from exc
        try:
            yield
        finally:
            handle.seek(0)
            if os.name == "nt":
                msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(handle.fileno(), fcntl.LOCK_UN)


def _write_entry(directory, index, payload):
    """Write and sync a complete entry before making it visible by rename."""
    destination = directory / f"{index:012d}.json"
    if destination.exists():
        raise ValueError("checkpoint generation already exists")
    digest = _sha(_canonical(payload))
    # Temporary files never match committed-generation names.
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(dir=directory, prefix=".pending-",
                                         delete=False) as stream:
            temporary = Path(stream.name)
            stream.write(_canonical({"payload": payload, "sha256": digest}))
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, destination)
        if os.name != "nt":
            fd = os.open(directory, os.O_RDONLY)
            try:
                os.fsync(fd)
            finally:
                os.close(fd)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
    return digest


def _entries(directory):
    return sorted(p for p in directory.iterdir() if _ENTRY.fullmatch(p.name))


def _read_entry(path):
    raw = path.read_bytes()
    try:
        item = json.loads(raw)
        if set(item) != {"payload", "sha256"} or _canonical(item) != raw:
            raise ValueError("noncanonical checkpoint entry")
        digest = _sha(_canonical(item["payload"]))
        if item["sha256"] != digest:
            raise ValueError("checkpoint checksum mismatch")
        return item["payload"], digest
    except (ValueError, TypeError, KeyError) as exc:
        raise ValueError(f"invalid checkpoint generation {path.name}") from exc


def _load(directory, identity=None, expected_tip=None):
    """Check every committed generation; never silently ignore a corrupt one."""
    entries = _entries(directory)
    if not entries:
        raise ValueError("no accepted evolution checkpoint")
    history = []
    prior = None
    rejected = 0
    terminal = None
    for index, path in enumerate(entries):
        if path.name != f"{index:012d}.json":
            raise ValueError("checkpoint generation gap")
        item, digest = _read_entry(path)
        if (not isinstance(item, dict) or type(item.get("schema")) is not int
                or item["schema"] != _SCHEMA or type(item.get("index")) is not int
                or item["index"] != index or item.get("previous_sha256") != prior
                or terminal is not None):
            raise ValueError("invalid checkpoint generation chain")
        if index == 0:
            try:
                stored_identity = item["identity"]
                config = stored_identity["configuration_id"]
                end = item["end_age_s"]
            except (KeyError, TypeError) as exc:
                raise ValueError("missing checkpoint identity") from exc
            if identity is not None and _canonical(identity) != _canonical(stored_identity):
                raise ValueError("incompatible durable checkpoint configuration or solver/source")
        if item.get("identity_sha256") != _sha(_canonical(stored_identity)):
            raise ValueError("checkpoint identity digest mismatch")
        count = item.get("rejected_steps")
        if type(count) is not int or count < rejected:
            raise ValueError("invalid checkpoint retry history")
        previous_rejected = rejected
        rejected = count
        if item.get("kind") == "accepted":
            try:
                state = restore_checkpoint(_canonical(item["state"]), config)
                step = positive(item["next_step_s"], "checkpoint next step")
            except (KeyError, TypeError, ValueError) as exc:
                raise ValueError(f"invalid accepted state in {path.name}") from exc
            if (index == 0 and (rejected != 0 or end != state.age_s + stored_identity["duration_s"]
                               or not math.isfinite(end) or end <= state.age_s
                               or step != stored_identity["initial_step_s"])):
                raise ValueError("invalid initial checkpoint policy")
            if (state.screening != stored_identity["screening"]
                    or state.be7_capture_sha256 != stored_identity["options"]["be7_capture"]
                    or state.profile.mass_total_g != stored_identity["boundary"]["mass_g"]):
                raise ValueError("checkpoint state incompatible with frozen physics")
            if history and (state.age_s <= history[-1].age_s or state.age_s > end
                            or state.energy is None
                            or not np.array_equal(state.mass_edges_g,history[-1].mass_edges_g)
                            or state.profile.eos != history[-1].profile.eos
                            or state.uniform_spectators != history[-1].uniform_spectators):
                raise ValueError("invalid checkpoint accepted-step order or physics")
            history.append(state)
            if len(history) - 1 > stored_identity["max_steps"]:
                raise ValueError("checkpoint exceeds frozen step limit")
        elif item.get("kind") == "terminal" and history:
            status, diagnostic = item.get("status"), item.get("diagnostic")
            if status not in ("core_h_depleted", "end_time", "max_steps", "rejected"):
                raise ValueError("invalid checkpoint terminal status")
            if (status == "rejected" and (not isinstance(diagnostic,str) or not diagnostic
                                          or rejected <= previous_rejected)
                    or status != "rejected" and (diagnostic is not None
                                                  or rejected != previous_rejected)):
                raise ValueError("invalid checkpoint terminal diagnostic or retries")
            last = history[-1]
            expected = ("core_h_depleted" if last.central_hydrogen<=1e-4 else
                        "end_time" if last.age_s>=end else
                        "max_steps" if len(history)-1>=stored_identity["max_steps"] else
                        "rejected")
            if status != expected:
                raise ValueError("checkpoint terminal status contradicts accepted history")
            terminal = EvolutionTrack(tuple(history), status, rejected, diagnostic)
        else:
            raise ValueError("invalid checkpoint generation type")
        prior = digest
    if expected_tip is not None and prior != expected_tip:
        raise ValueError("checkpoint tip differs from expected backup digest")
    return history, rejected, step, end, terminal, prior, len(entries)


def checkpoint_summary(checkpoint_dir):
    """Verify on-disk chain and state checksums; return a backup tip digest.

    This does not validate externally supplied callback/source compatibility;
    evolve_durable(resume=True) performs that check with the live inputs.
    """
    directory = Path(checkpoint_dir)
    if not directory.is_dir():
        raise ValueError("checkpoint directory does not exist")
    with _locked(directory):
        history, rejected, _, _, terminal, digest, generations = _load(directory)
        return {"accepted_steps": len(history) - 1, "last_age_s": history[-1].age_s,
                "rejected_steps": rejected, "tip_sha256": digest,
                "generations": generations,
                "status": terminal.status if terminal else "interrupted"}


def run_durable(initial,boundary,scales,opacity,*,checkpoint_dir,configuration_id,
                duration_s,initial_step_s,min_step_s,max_steps,screening,
                source_files,resume,expected_tip,solver_options):
    duration = positive(duration_s, "duration")
    step = positive(initial_step_s, "initial step")
    minimum = positive(min_step_s, "minimum step")
    if minimum > step or type(max_steps) is not int or max_steps < 1:
        raise ValueError("invalid timestep policy")
    if type(resume) is not bool or (resume and initial is not None) or (
            not resume and not isinstance(initial, EvolutionState)):
        raise ValueError("resume requires initial=None; a new run needs an EvolutionState")
    if expected_tip is not None and (not resume or not isinstance(expected_tip, str)
                                     or _HEX.fullmatch(expected_tip) is None):
        raise ValueError("expected_tip is a SHA256 for resume only")
    identity = _identity(configuration_id,boundary,scales,opacity,source_files,
                         duration,step,minimum,max_steps,screening,solver_options)
    identity_sha = _sha(_canonical(identity))
    directory = Path(checkpoint_dir)
    if resume and not directory.is_dir():
        raise ValueError("checkpoint directory does not exist")
    with _locked(directory):
        if resume:
            history,rejected,step,end,terminal,prior,index = _load(
                directory,identity,expected_tip)
            if terminal is not None:
                return terminal
        else:
            if _entries(directory):
                raise ValueError("checkpoint directory contains an existing run; use resume")
            if (initial.screening != screening
                    or initial.be7_capture_sha256 != _capture_source(solver_options["be7_capture"])
                    or initial.profile.mass_total_g != boundary.mass_g):
                raise ValueError("initial state incompatible with frozen inputs")
            end = initial.age_s + duration
            if not math.isfinite(end) or end <= initial.age_s:
                raise ValueError("invalid end time")
            history,rejected,prior,index = [initial],0,None,0

        def commit(kind, **values):
            nonlocal index,prior
            payload = {"schema": _SCHEMA, "identity_sha256": identity_sha,
                       "index": index, "kind": kind, "previous_sha256": prior,
                       **values}
            if index == 0:
                payload.update(identity=identity,end_age_s=end)
            prior = _write_entry(directory,index,payload)
            index += 1

        def accept(state, retries, next_step):
            commit("accepted",state=json.loads(make_checkpoint(state,configuration_id)),
                   rejected_steps=retries,next_step_s=next_step)

        if not resume:
            accept(initial,rejected,step)
        track = _evolve_progress(history,rejected,step,end,minimum,max_steps,
                                 boundary,scales,opacity,screening,solver_options,accept)
        commit("terminal",status=track.status,diagnostic=track.diagnostic,
               rejected_steps=track.rejected_steps)
        return track
