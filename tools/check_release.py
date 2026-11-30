#!/usr/bin/env python3
"""Validate the source commit and version selected for package publication."""
import os
from pathlib import Path
import subprocess


def validate_release(version, ref_type, ref_name, commit, main_commit):
    if ref_type != "tag":
        raise ValueError("Run this workflow on a reviewed release tag")
    if ref_name != "v" + version:
        raise ValueError("Release tag must match the version in pyproject.toml")
    if commit != main_commit:
        raise ValueError(
            "Release tag must point to the current main commit. "
            "Merge all release changes before creating the version tag."
        )


def main():
    import tomllib

    root = Path(__file__).resolve().parents[1]
    with (root / "pyproject.toml").open("rb") as handle:
        project = tomllib.load(handle)["project"]

    def revision(ref):
        return subprocess.check_output(
            ["git", "rev-parse", "--verify", ref], cwd=root, text=True
        ).strip()
    validate_release(
        project["version"], os.environ["REF_TYPE"], os.environ["REF_NAME"],
        revision("HEAD"), revision("refs/remotes/origin/main"),
    )
    print(f"Validated release v{project['version']} at {revision('HEAD')}")
    print(f"Author metadata: {project.get('authors', [])}")


if __name__ == "__main__":
    main()
