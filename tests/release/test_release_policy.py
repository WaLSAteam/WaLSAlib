"""Release source selection and author metadata validation."""
from email.message import EmailMessage
from email.headerregistry import Address
import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]


def load_tool(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "tools" / (name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("ref_type, ref_name, commit, main_commit, error", [
    ("tag", "v1.1.1", "current", "current", None),
    ("branch", "main", "current", "current", "reviewed release tag"),
    ("tag", "v1.1.0", "current", "current", "must match the version"),
    ("tag", "v1.1.1", "older", "current", "current main commit"),
])
def test_release_source_selection(ref_type, ref_name, commit, main_commit, error):
    validate = load_tool("check_release").validate_release
    args = ("1.1.1", ref_type, ref_name, commit, main_commit)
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
    for extra in ("softg", "soft-extras", "softg-gui", "walsatools"):
        metadata["Provides-Extra"] = extra
    if changed_field:
        if changed_field in metadata:
            del metadata[changed_field]
        metadata[changed_field] = "outdated"
        with pytest.raises(AssertionError, match="differs from pyproject.toml"):
            audit.check_metadata(metadata.as_bytes())
    else:
        audit.check_metadata(metadata.as_bytes())
