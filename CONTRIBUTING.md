# Contributing

Discuss new methods or modules in a GitHub issue before submitting a pull request. Include documentation, dependencies, license information, citation details, and numerical and interface tests appropriate to the method.

## Development environment

Use Python 3.10 or newer and a virtual environment:

```bash
pip install -e '.[test,build]'
```

Install the `softg` extra for ML development and validation.

## Validation

```bash
python tools/sync_upstreams.py --check
python -m pytest tests/release
python -m build
python -m twine check --strict dist/*
python tools/check_dist.py dist
```

Document API changes, scientific assumptions, and compatibility requirements. Include reproducible examples or reference results for numerical changes.

## Package structure

Public packages and modules are listed in `pyproject.toml`, `build_support.py`, and `MANIFEST.in`. Update these lists when adding a module. Distribution checks enforce the declared package contents.

Sources under `src/WaLSAlib/_vendor` are generated from the pinned snapshots in `vendor/`. Use `tools/sync_upstreams.py` to regenerate them. See [upstream components](docs/upstream.md) for the update procedure and [publishing](docs/release.md) for release instructions.

Keep machine-specific configuration, datasets, model checkpoints, and generated outputs outside version control. Review staged changes before committing.

Follow [.github/CODE_OF_CONDUCT.md](.github/CODE_OF_CONDUCT.md) and report security concerns as described in [.github/SECURITY.md](.github/SECURITY.md).
