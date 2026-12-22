# Publishing WaLSAlib

Releases use the version in `pyproject.toml` and a matching Git tag named `v<version>`. The `publish.yml` workflow supports TestPyPI and PyPI through GitHub Trusted Publishing.

## Account and repository configuration

1. Configure separate PyPI and TestPyPI accounts with verified email addresses and two-factor authentication.
2. Register a GitHub Trusted Publisher on each index: owner `WaLSAteam`, repository `WaLSAlib`, workflow filename `publish.yml`, and environment `pypi` or `testpypi`. Use a pending publisher for a project that does not yet exist.
3. Create the matching GitHub environments with required reviewers. Select allowed release tags under deployment branches and tags. If a single maintainer starts and approves releases, leave prevent-self-review disabled.
4. Disable administrator bypass of environment protection rules. Configure branch and tag protection for the project's release policy.

Trusted Publishing uses short-lived credentials; API token secrets are not required.

References: [PyPA publishing guide](https://packaging.python.org/en/latest/guides/publishing-package-distribution-releases-using-github-actions-ci-cd-workflows/) and [PyPI Trusted Publishers](https://docs.pypi.org/trusted-publishers/adding-a-publisher/).

## Build and validate

The build commands below use a POSIX shell (macOS, Linux, or Git Bash on Windows).

```bash
python3.12 -m venv .venv
. .venv/bin/activate
pip install '.[build,test,softg]'
python tools/sync_upstreams.py --check
release_dist=$(mktemp -d)
python -m build --outdir "$release_dist"
python -m twine check --strict "$release_dist"/*
python tools/check_dist.py "$release_dist"
pip install --force-reinstall --no-deps "$release_dist"/*.whl
python -m pytest tests/release
```

CI validates base installations on Python 3.10, 3.12, and 3.13 and ML integration on Python 3.12. It builds and installs the wheel, rebuilds a wheel from the source distribution, and runs the release suite. GPU and desktop workflows require validation on their target platforms.

## Release procedure

1. Review the public API, numerical validation, dependencies, citations, licences, and changelog. Set the package version in `pyproject.toml`. Ensure the first changelog heading and README version badge match the package version before creating the release tag.
2. Merge all approved release changes, including package metadata, to `main`. Confirm its checks pass, then create a matching `v<version>` tag at that exact commit. The publishing workflow requires the tag to point to the current `main` commit.
3. Open GitHub Actions and manually run **Publish reviewed release** on the version tag, selecting `testpypi` for the rehearsal. TestPyPI is optional and separate from production PyPI; a successful TestPyPI upload does not publish to production.
4. Approve the TestPyPI environment job. Inspect the uploaded version, author name and email, dependencies, licences, and distributions, then validate installation in a fresh environment. Install runtime dependencies separately from PyPI; install the TestPyPI wheel with `--no-deps --only-binary=:all:`.
5. Keep `main` at the tagged commit until both publishing runs are complete. Run the workflow on the same tag with target `pypi`. After validation succeeds, approve the production environment job.
6. Verify installation of the exact published version and the public imports from an empty directory. Create the GitHub release notes and check archive and citation metadata.

The workflow accepts version tags matching `pyproject.toml`. It builds and validates artifacts before uploading the wheel and source distribution together. Published versions are immutable; use a new version and tag for a subsequent release.

## Release tags and development installations

A release tag identifies a fixed source snapshot. Commits on `main` do not update an existing tag or an uploaded package. Once published, retain the tag and use a new version and tag for corrections. Development on `main` may continue after publication; it does not change the released version.

Before approving an upload, confirm the workflow's source tag, commit, version, and author metadata. If `main` advances after a publishing run starts, cancel that run and review the release source again before approval.

An editable installation (`pip install -e .`) imports code from its source checkout. Pulling another checkout or installing the package in another environment does not update it. To use the published release, use a fresh virtual environment or replace the editable installation with `pip install --upgrade WaLSAlib`. Confirm the loaded source with `WaLSAlib.__file__` and the installed distribution version with `importlib.metadata.version("WaLSAlib")`.
