"""Use the repository name for the distribution and Python package."""
import keyword
import os
import re
import subprocess
import tomllib
from pathlib import Path


def repository_name():
    slug = os.environ.get("GITHUB_REPOSITORY")
    if not slug:
        remote = subprocess.check_output(["git", "remote", "get-url", "origin"], text=True)
        slug = remote.strip().rstrip("/").removesuffix(".git")
    return slug.rsplit("/", 1)[-1]


def module_name(name: str) -> str:
    module = name.replace("-", "_")
    if module[0].isdigit() or keyword.iskeyword(module):
        return "sim_" + module
    return module


def prepare_package(root: Path, repository: str) -> str:
    name = re.sub(r"[-_.]+", "-", repository.lower())
    if not re.fullmatch(r"[a-z0-9]+(?:-[a-z0-9]+)*", name):
        raise ValueError(f"{repository!r} must map to a Python distribution name")

    metadata = root / "pyproject.toml"
    text = metadata.read_text(encoding="utf-8")
    current = tomllib.loads(text)["project"]["name"]
    if current == name:
        return name
    if current != "sim-template":
        raise ValueError(f"Project {current!r} does not match repository {name!r}")

    source = root / "src" / "sim_template"
    target = source.with_name(module_name(name))
    if target.exists():
        raise FileExistsError(target)
    updated = text.replace('name = "sim-template"', f'name = "{name}"', 1)
    if tomllib.loads(updated)["project"]["name"] != name:
        raise ValueError("Could not update the starter name in pyproject.toml")
    source.rename(target)
    metadata.write_text(updated, encoding="utf-8", newline="\n")
    return name


if __name__ == "__main__":
    name = prepare_package(Path.cwd(), repository_name())
    print(f"Distribution {name}, import {module_name(name)}")
