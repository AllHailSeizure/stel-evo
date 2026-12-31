#!/usr/bin/env bash
# One isolated, opt-in MESA 26.4.1 module build. No source or binary artifacts.
set -euo pipefail
: "${RUNNER_TEMP:?must run on an isolated CI runner}"
: "${GITHUB_WORKSPACE:?missing checkout path}"
if [[ "${GITHUB_ACTIONS:-}" != "true" || "${RUNNER_OS:-}" != "Linux" ]]; then
    echo "This build preflight is for a disposable Linux GitHub runner only."
    exit 2
fi
evidence="$GITHUB_WORKSPACE/mesa-reference-evidence"
mkdir -p "$evidence"
work=$(mktemp -d "$RUNNER_TEMP/stel-mesa-reference.XXXXXXXX")
exec > >(tee "$evidence/build.log") 2>&1
echo "Reference workspace: $work"
df -h "$RUNNER_TEMP"
free -h

# Official MESA install documentation requires 20 GB; require 25 GiB before
# downloading the source and SDK. Reclaim only preinstalled SDKs on this
# disposable, explicitly opted-in runner, not data in the checkout.
need=$((25 * 1024 * 1024))
available=$(df -Pk "$RUNNER_TEMP" | awk 'NR==2 {print $4}')
if (( available < need )); then
    for path in /usr/local/lib/android /usr/share/dotnet /opt/ghc /usr/local/share/boost; do
        if [[ -d "$path" ]]; then
            echo "Reclaiming disposable runner SDK: $path"
            sudo rm -rf -- "$path"
        fi
    done
fi
df -h "$RUNNER_TEMP"
available=$(df -Pk "$RUNNER_TEMP" | awk 'NR==2 {print $4}')
if (( available < need )); then
    echo "Insufficient disk for defensible MESA build; stopping without download."
    exit 3
fi

mkdir -p "$work/downloads" "$work/source" "$work/sdk"
cd "$work/downloads"
# Published author MD5 checksums are pre-pinned. Capture SHA256 independently
# for future reproduction; no repeated downloads on failure.
curl --fail --location --max-time 900 \
    'https://zenodo.org/records/19722306/files/mesa-26.04.1.zip?download=1' -o mesa.zip
echo '994fd28f38da92efc80e38ca11d8317b  mesa.zip' | md5sum --check
sha256sum mesa.zip | tee "$evidence/source-sha256.txt"
curl --fail --location --max-time 300 \
    'https://zenodo.org/records/19210930/files/mesasdk-x86_64-linux-26.3.2.tar.gz?download=1' -o sdk.tar.gz
echo '15b90f53f5502550a24f2d2bbf4c6f65  sdk.tar.gz' | md5sum --check
sha256sum sdk.tar.gz | tee "$evidence/sdk-sha256.txt"
unzip -q mesa.zip -d "$work/source"
tar -xzf sdk.tar.gz -C "$work/sdk"
rm -- mesa.zip sdk.tar.gz
df -h "$RUNNER_TEMP"

export MESA_DIR
MESA_DIR=$(dirname "$(find "$work/source" -maxdepth 2 -type f -name install -print -quit)")
test -f "$MESA_DIR/install"
export MESASDK_ROOT
MESASDK_ROOT=$(dirname "$(dirname "$(find "$work/sdk" -maxdepth 4 -type f -name mesasdk_init.sh -print -quit)")")
test -f "$MESASDK_ROOT/bin/mesasdk_init.sh"
sudo apt-get update -qq
sudo apt-get install -y tcsh libx11-dev zlib1g-dev
set +u
# The official SDK initialization script is not designed for nounset.
source "$MESASDK_ROOT/bin/mesasdk_init.sh"
set -u
export NPROCS=2 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
ulimit -s unlimited
gfortran --version | head -1
if [[ -f "$MESA_DIR/data/version_number" ]]; then cat "$MESA_DIR/data/version_number"; fi
cd "$MESA_DIR"
mkdir -p lib include

# Follow the official 26.4.1 install prefix through EOS and kap, including
# upstream module tests. Do not compile star/gyre or submit any TestHub logs.
for module in const utils math mtx auto_diff forum num interp_1d interp_2d; do
    echo "Building MESA module: $module"
    if [[ "$module" == "utils" ]]; then (cd "$module" && ./i1)
    else (cd "$module" && ./i1p)
    fi
done
[[ -r data/chem_data ]] || (cd chem && ./build_data_and_export)
(cd chem && ./i1p)
[[ -r data/colors_data/.extraction_complete ]] || (cd colors && ./build_data_and_export)
(cd colors && ./i1p)
[[ -r data/eosDT_data ]] || (cd eos && ./build_data_and_export)
(cd eos && ./i1p)
[[ -r data/kap_data ]] || (cd kap && ./build_data_and_export)
(cd kap && ./i1p)

# The probe is our own source and uses the official test makefile, without
# replacing an upstream physics module or modifying its data.
cp "$GITHUB_WORKSPACE/scripts/mesa_reference_smoke.f90" "$MESA_DIR/kap/test/src/"
make -C "$MESA_DIR/kap/test/make" SAMPLE_SRCS=mesa_reference_smoke.f90 \
    SAMPLE=../stel_mesa_reference_smoke ../stel_mesa_reference_smoke
test -x "$MESA_DIR/kap/test/stel_mesa_reference_smoke"
cat > "$evidence/smoke-input.txt" <<'INPUT'
1 100 1.5e7 0.70 0 0 0.28 0 0 0 0.003 0 0 0.001 0 0 0.016 0 0
2 1e-7 6000 0.70 0 0 0.28 0 0 0 0.003 0 0 0.001 0 0 0.016 0 0
3 0.01 1e6 0.69999996 0 0 0.28 1e-8 1e-8 1e-8 0.003 0 0 0.001 0 0 0.016 1e-8 0
INPUT
# Run from the module test directory, as the official samples do.
(cd "$MESA_DIR/kap/test" && ./stel_mesa_reference_smoke < "$evidence/smoke-input.txt") | tee "$evidence/smoke-output.txt"
python - "$evidence/smoke-output.txt" <<'PY'
import json, math, sys
from pathlib import Path
p=Path(sys.argv[1])
rows=[]
for line in p.read_text().splitlines():
    if line.startswith("RESULT "):
        parts=line.split()
        x=list(map(float,parts[2:]))
        assert len(x)==27 and all(math.isfinite(v) for v in x), line
        assert abs(x[19]/x[0]-1)<=1e-6, "EOS pressure inverse smoke discrepancy"
        assert abs(sum(x[20:])-1)<=1e-6, "EOS blend fractions do not sum to one"
        assert abs(x[18])<=1e-8, "Type2 fraction nonzero in Type1 smoke"
        rows.append(dict(case=int(parts[1]),rho=x[0],temperature=x[1],rho_inverse=x[19],
                         gas_pressure=x[5],total_pressure=x[6],energy=x[7],Cv=x[9],
                         total_opacity=x[14],radiative_opacity=x[15],eos_blend=x[20:]))
assert [r["case"] for r in rows]==[1,2,3], "Missing smoke case"
(p.parent/"smoke-summary.json").write_text(json.dumps(dict(
    rows=rows, validated_evolving_eos=False, matched_track=False),indent=2))
PY
echo "Independent MESA EOS/kap smoke completed; no M3 gate closed."
