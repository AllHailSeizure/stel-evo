"""Fast offline layout and repository hygiene checks."""
import argparse
import re
import subprocess
from pathlib import Path


def git(root, *args):
    return subprocess.check_output(["git", "-C", str(root), *args]).decode("utf-8")


def top_markdown(path):
    return "/" not in path and path.lower().endswith(".md")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--diff-base")
    args = parser.parse_args()
    root = args.root
    errors = []
    for path in root.iterdir():
        if path.is_dir() and re.fullmatch(r"m[0-9]+", path.name, flags=re.IGNORECASE):
            errors.append(f"milestone directory: {path.name}")
    for path in git(root, "ls-files", "-z").split("\0"):
        if path.lower().endswith((".npy", ".npz", ".h5", ".hdf5")):
            errors.append(f"tracked generated/data archive: {path}")
    if args.diff_base:
        base = git(root, "merge-base", args.diff_base, "HEAD").strip()
        changed = [p for p in git(root, "diff", "--name-only", "-z", base, "HEAD").split("\0") if p]
        if any(map(top_markdown, changed)) and not all(map(top_markdown, changed)):
            errors.append("top-level Markdown changes must ship separately from code/configuration")
    for error in errors:
        print(f"repo hygiene: {error}")
    if not errors:
        print("repo hygiene: clean")
    return bool(errors)


if __name__ == "__main__":
    raise SystemExit(main())
