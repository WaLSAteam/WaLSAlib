#!/usr/bin/env python3
# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0

"""Audit wheel and sdist contents, licenses, and PyPI metadata before upload."""
from email.parser import BytesParser
from email.utils import getaddresses
import json
from pathlib import Path, PurePosixPath
import sys
import tarfile
import zipfile

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from build_support import ReleaseBuildPy

EXPECTED_MODULES = {
    package.replace(".", "/") + "/" + module + ".py"
    for package, modules in ReleaseBuildPy._native.items() for module in modules
}
FORBIDDEN = ("__pycache__", "examples/", "student/", ".ds_store")


def check_names(names):
    for name in names:
        if any(word in name.lower() for word in FORBIDDEN) or name.lower().endswith((".pyc", ".pt", ".fits", ".npy", ".npz", ".fits.gz", ".fits.fz", ".fit.gz", ".fts.gz", ".pro", ".m", ".idl")):
            raise ValueError(f"Unexpected release content: {name}")
        path = PurePosixPath(name)
        if path.is_absolute() or ".." in path.parts:
            raise ValueError(f"Unsafe archive path: {name}")


def sdist_files():
    files = {
        "CHANGELOG.md", "CONTRIBUTING.md", "LICENSE", "MANIFEST.in", "PKG-INFO",
        "README.md", "THIRD_PARTY_NOTICES.md", "build_support.py", "pyproject.toml",
        "setup.cfg", "docs/release.md", "docs/upstream.md",
        "tests/release/test_public_api.py", "tests/release/test_guide.py", "tools/check_dist.py",
        "tools/sync_upstreams.py", "tools/check_release.py",
        "tests/release/test_release_policy.py", "vendor/upstream-lock.json",
        "tools/upstream_report.py", "tests/release/test_upstream_report.py",
    }
    files.update("tests/release/brightpoints/" + name for name in ['__init__.py', 'fixtures.py', 'test_api.py', 'test_diagnostics.py', 'test_empty.py', 'test_encounters.py', 'test_photometry.py', 'test_sunrise.py', 'test_integration.py', 'test_temporal.py'])
    files.update({
        'tests/release/boundary/test_boundary_api.py',
        'tests/release/boundary/test_convex_hull.py',
        'tests/release/boundary/test_geometry_reference.py',
        'tests/release/boundary/test_eigenfunctions.py',
        'tests/release/boundary/test_eigenfunctions_reference.py',
        'tests/release/boundary/test_irregular_synthetic_example.py',
        'tests/release/boundary/test_pore_boundary.py',
        'tests/release/boundary/test_pore_boundary_observed.py',
        'tests/release/boundary/data/geometry_reference/README.md',
        'tests/release/boundary/data/geometry_reference/dense.txt',
        'tests/release/boundary/data/geometry_reference/geometry.txt',
        'tests/release/boundary/data/geometry_reference/intensities.txt',
        'tests/release/boundary/data/geometry_reference/mac_finite.txt',
        'tests/release/boundary/data/geometry_reference/mac_nan.txt',
        'tests/release/boundary/data/geometry_reference/modes_finite.txt',
        'tests/release/boundary/data/geometry_reference/modes_nan.txt',
        'tests/release/boundary/data/geometry_reference/polygon.txt',
        'tests/release/boundary/data/geometry_reference/provenance.json',
        'tests/release/boundary/data/geometry_reference/radial.txt',
        'tests/release/boundary/data/geometry_reference/thresholds.txt',
    })
    files.update("src/" + name for name in EXPECTED_MODULES)
    lock = json.loads((ROOT / "vendor/upstream-lock.json").read_text())
    for component, config in lock["components"].items():
        files.update(f"vendor/{component}/{name}" for name in config["files"])
    return files


def check_sdist_files(names):
    metadata_files = {
        "PKG-INFO", "SOURCES.txt", "dependency_links.txt", "requires.txt", "top_level.txt", "entry_points.txt",
    }
    allowed = sdist_files()
    for name in names:
        path = PurePosixPath(name)
        package_metadata = (
            len(path.parts) == 2
            and path.parts[0].lower() == "walsalib.egg-info"
            and path.parts[1] in metadata_files
        )
        if name not in allowed and not package_metadata:
            raise ValueError(f"File absent from the source distribution manifest: {name}")


def check_metadata(content):
    metadata = BytesParser().parsebytes(content)
    with (ROOT / "pyproject.toml").open("rb") as handle:
        project = tomllib.load(handle)["project"]
    assert metadata["Name"] == project["name"]
    assert metadata["Version"] == project["version"], "Distribution version differs from pyproject.toml"
    authors = project.get("authors", [])
    names = ", ".join(author["name"] for author in authors if "email" not in author) or None
    addresses = [(author.get("name", ""), author["email"]) for author in authors if "email" in author]
    assert metadata.get("Author") == names, "Distribution author differs from pyproject.toml"
    assert getaddresses(metadata.get_all("Author-email", [])) == addresses, "Distribution author email differs from pyproject.toml"
    assert metadata["Requires-Python"] == ">=3.10"
    assert metadata["License-Expression"] == "Apache-2.0 AND GPL-3.0-only"
    assert len(metadata.get_all("License-File", [])) == 4
    assert {"guide", "softg", "soft-extras", "softg-gui", "walsatools"} <= set(metadata.get_all("Provides-Extra", []))
    return metadata


def audit(directory):
    wheels = list(Path(directory).glob("*.whl"))
    sdists = list(Path(directory).glob("*.tar.gz"))
    if len(wheels) != 1 or len(sdists) != 1:
        raise ValueError("Expected exactly one wheel and one source distribution")
    with zipfile.ZipFile(wheels[0]) as archive:
        names = archive.namelist()
        check_names(names)
        assert {name for name in names if name.endswith(".py")} == EXPECTED_MODULES
        metadata_name = next(n for n in names if n.endswith(".dist-info/METADATA"))
        metadata = check_metadata(archive.read(metadata_name))
        prefix = metadata_name.removesuffix("METADATA")
        for license_file in metadata.get_all("License-File"):
            assert prefix + "licenses/" + license_file in names
    with tarfile.open(sdists[0]) as archive:
        members = archive.getmembers()
        assert all(m.isfile() or m.isdir() for m in members), "No archive links permitted"
        names = [m.name.partition("/")[2] for m in members if m.isfile()]
        check_names(names)
        check_sdist_files(names)
        assert {n.removeprefix("src/") for n in names if n.startswith("src/WaLSAlib/") and n.endswith(".py")} == EXPECTED_MODULES
        assert {"tests/release/brightpoints/test_temporal.py", "build_support.py", "tools/sync_upstreams.py", "vendor/upstream-lock.json", "THIRD_PARTY_NOTICES.md", "vendor/SoFT/LICENSE", "vendor/SoFTg/LICENSE"} <= set(names)
        pkg_info = next(m for m in members if m.name.count("/") == 1 and m.name.endswith("/PKG-INFO"))
        assert check_metadata(archive.extractfile(pkg_info).read())["Version"] == metadata["Version"]
    print(f"Audited {wheels[0].name} and {sdists[0].name}: release modules, licenses, metadata, exclusions OK")


if __name__ == "__main__":
    audit(sys.argv[1] if len(sys.argv) > 1 else ROOT / "dist")
