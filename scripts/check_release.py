"""Check the manual release request before building or creating a tag."""
import os
import tomllib
from pathlib import Path

from packaging.version import Version

from prepare_package import prepare_package


def validate(name, committed, requested):
    if name == "sim-template":
        raise ValueError("Create a repository from this template before publishing")
    version = Version(committed)
    if version == Version("0.0.0") or version.local is not None:
        raise ValueError("Choose a release version without a local identifier")
    if requested != committed or requested != str(version):
        raise ValueError("The requested version must match the normalized project version")
    return version


def main():
    name = prepare_package(Path.cwd(), os.environ["REPOSITORY_NAME"])
    with Path("pyproject.toml").open("rb") as file:
        project = tomllib.load(file)["project"]
    version = validate(name, project["version"], os.environ["REQUESTED_VERSION"])
    for filename in ("LICENSE.md", "README.md"):
        if not Path(filename).read_bytes().strip():
            raise SystemExit(f"{filename} is empty")
    with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as output:
        print(f"name={name}", file=output)
        print(f"version={version}", file=output)
        print(f"prerelease={str(version.is_prerelease).lower()}", file=output)


if __name__ == "__main__":
    main()
