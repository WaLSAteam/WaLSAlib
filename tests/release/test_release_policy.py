# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0

"""Release source selection and author metadata validation."""
from email.message import EmailMessage
from email.headerregistry import Address
import importlib.util
from importlib.metadata import version
import re
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]


def load_tool(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "tools" / (name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("ref_type, ref_name, commit, main_commit, error", [
    ("tag", "matching", "current", "current", None),
    ("branch", "main", "current", "current", "reviewed release tag"),
    ("tag", "v0.0.0", "current", "current", "must match the version"),
    ("tag", "matching", "older", "current", "current main commit"),
])
def test_release_source_selection(ref_type, ref_name, commit, main_commit, error):
    validate = load_tool("check_release").validate_release
    audit = load_tool("check_dist")
    with (ROOT / "pyproject.toml").open("rb") as handle:
        package_version = audit.tomllib.load(handle)["project"]["version"]
    if ref_name == "matching":
        ref_name = "v" + package_version
    args = (package_version, ref_type, ref_name, commit, main_commit)
    if error:
        with pytest.raises(ValueError, match=error):
            validate(*args)
    else:
        validate(*args)


@pytest.mark.parametrize("changed_field", [None, "Version", "Author", "Author-email"])
def test_distribution_metadata_matches_project(changed_field):
    audit = load_tool("check_dist")
    with (ROOT / "pyproject.toml").open("rb") as handle:
        project = audit.tomllib.load(handle)["project"]
    metadata = EmailMessage()
    metadata["Name"] = project["name"]
    metadata["Version"] = project["version"]
    names = [author["name"] for author in project.get("authors", []) if "email" not in author]
    addresses = [Address(author.get("name", ""), addr_spec=author["email"]) for author in project.get("authors", []) if "email" in author]
    if names:
        metadata["Author"] = ", ".join(names)
    if addresses:
        metadata["Author-email"] = ", ".join(str(address) for address in addresses)
    metadata["Requires-Python"] = ">=3.10"
    metadata["License-Expression"] = "Apache-2.0 AND GPL-3.0-only"
    for path in ("LICENSE", "THIRD_PARTY_NOTICES.md", "vendor/SoFT/LICENSE", "vendor/SoFTg/LICENSE"):
        metadata["License-File"] = path
    for extra in ("guide", "softg", "soft-extras", "softg-gui", "walsatools"):
        metadata["Provides-Extra"] = extra
    if changed_field:
        if changed_field in metadata:
            del metadata[changed_field]
        metadata[changed_field] = "outdated"
        with pytest.raises(AssertionError, match="differs from pyproject.toml"):
            audit.check_metadata(metadata.as_bytes())
    else:
        audit.check_metadata(metadata.as_bytes())


def test_release_version_matches_installed_package_and_public_documents():
    audit = load_tool("check_dist")
    with (ROOT / "pyproject.toml").open("rb") as handle:
        package_version = audit.tomllib.load(handle)["project"]["version"]
    headings = re.findall(r"^## (.+)$", (ROOT / "CHANGELOG.md").read_text(), re.M)
    assert headings[0] == package_version, "Changelog must name the package version"
    badge = re.search(r"/badge/WaLSAlib-v([^/]+)-0066cc", (ROOT / "README.md").read_text())
    assert badge and badge.group(1) == package_version, "README badge must match the package version"
    assert version("WaLSAlib") == package_version, "Tests must use the matching installed distribution"


@pytest.mark.parametrize("filename", ["routine.pro", "routine.PRO", "routine.m", "routine.M", "routine.idl"])
def test_distribution_rejects_other_language_sources(filename):
    with pytest.raises(ValueError, match="Unexpected release content"):
        load_tool("check_dist").check_names([filename])


def test_repository_source_inventory():
    if not (ROOT / ".git").exists():
        pytest.skip("Repository inventory requires a Git checkout.")
    paths = subprocess.check_output(
        ["git", "ls-files", "--cached", "--others", "--exclude-standard", "-z"], cwd=ROOT,
    ).decode("utf-8").split("\0")
    unexpected = [name for name in paths if Path(name).suffix.lower() in {".pro", ".m", ".idl"}]
    assert not unexpected, f"Unexpected source files in the repository: {unexpected}"
