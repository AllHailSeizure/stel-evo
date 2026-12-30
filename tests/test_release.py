"""Exercise the same naming and version checks used for release builds."""
import tomllib
from pathlib import Path
from tempfile import TemporaryDirectory

import pytest
from packaging.version import Version

from check_release import validate
from prepare_package import prepare_package, repository_name


@pytest.fixture
def starter():
    with TemporaryDirectory() as directory:
        root = Path(directory)
        (root / "pyproject.toml").write_text('[project]\nname = "sim-template"\n')
        source = root / "src" / "sim_template"
        source.mkdir(parents=True)
        (source / "__init__.py").write_text('__version__ = "1.0.0"\n')
        yield root


def test_repository_name_drives_build_and_import(starter, monkeypatch):
    monkeypatch.setenv("GITHUB_REPOSITORY", "owner/Wave_Lab.v2")
    assert prepare_package(starter, repository_name()) == "wave-lab-v2"
    with (starter / "pyproject.toml").open("rb") as file:
        assert tomllib.load(file)["project"]["name"] == "wave-lab-v2"
    assert (starter / "src" / "wave_lab_v2" / "__init__.py").is_file()
    assert prepare_package(starter, repository_name()) == "wave-lab-v2"


def test_existing_package_is_preserved(starter):
    (starter / "src" / "wave_lab").mkdir()
    with pytest.raises(FileExistsError):
        prepare_package(starter, "wave-lab")
    assert (starter / "src" / "sim_template" / "__init__.py").is_file()
    prepare_package(starter, "example")
    with pytest.raises(ValueError, match="does not match"):
        prepare_package(starter, "another-example")


@pytest.mark.parametrize("name, module", [("2d-lab", "sim_2d_lab"), ("class", "sim_class")])
def test_importable_module_name(starter, name, module):
    assert prepare_package(starter, name) == name
    assert (starter / "src" / module / "__init__.py").is_file()


def test_reject_invalid_distribution_name(starter):
    with pytest.raises(ValueError, match="distribution"):
        prepare_package(starter, "bad/name")


def test_matching_release():
    assert validate("wave-lab", "1.0.0", "1.0.0") == Version("1.0.0")
    assert validate("wave-lab", "1.0rc1", "1.0rc1").is_prerelease


@pytest.mark.parametrize("name, committed, requested", [
    ("sim-template", "1.0.0", "1.0.0"),
    ("wave-lab", "0.0.0", "0.0.0"),
    ("wave-lab", "1.0+local", "1.0+local"),
    ("wave-lab", "1.0.0", "1.0.1"),
])
def test_reject_invalid_release(name, committed, requested):
    with pytest.raises(ValueError):
        validate(name, committed, requested)
