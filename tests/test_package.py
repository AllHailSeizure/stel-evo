"""Check that the public package and distribution agree on the version."""
import tomllib
from importlib import import_module
from importlib.metadata import version
from pathlib import Path

from prepare_package import module_name


def test_package_version():
    with (Path(__file__).resolve().parents[1] / "pyproject.toml").open("rb") as file:
        project = tomllib.load(file)["project"]
    name = project["name"]
    package = import_module(module_name(name))
    assert package.__version__ == version(name) == project["version"]
