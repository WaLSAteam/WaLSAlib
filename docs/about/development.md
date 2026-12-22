# Development

## Package Layout :material-package-variant-closed:

The repository is organised around a Python package, reproducible examples, and documentation. The main components are shown below.

```text
WaLSAlib/
├── src/WaLSAlib/                   # Public interfaces and native routines
│   ├── linefit/                    # LineFit implementation
│   ├── brightpoints/               # Compact-feature measurements
│   ├── ConvexHull.py, PoreBoundary.py # Geometry and segmentation namespaces
│   ├── WaLSA_ConvexHull.py          # Threshold boundaries and convex geometry
│   ├── WaLSA_PoreBoundary.py        # Active contours and sequence quality checks
│   ├── WaLSA_Eigenfunctions.py      # Sparse Dirichlet domain solver
│   ├── SoFT.py, SoFTg.py           # Public component namespaces
│   └── _vendor/                    # Generated bundled runtime sources
├── vendor/                        # Pinned upstream source snapshots and licences
├── examples/LineFit_Frontiers/     # Publication notebooks, testbed, and products
├── examples/BrightPoints/          # Sᴜɴʀɪꜱᴇ tracking and synthetic bright-point recovery
├── examples/ConvexHull_SolarPore/   # Pore boundaries and eigenfunction references
├── docs/                          # Markdown pages, theme, and example extracts
├── tests/release/                  # Interface, numerical, and distribution checks
├── tools/                         # Source-sync and release validation tools
├── pyproject.toml                 # Package metadata and dependencies
├── mkdocs.yml                     # Documentation configuration
├── LICENSE                        # Native-code licence
└── THIRD_PARTY_NOTICES.md          # Bundled-component attribution and terms
```

| Directory | Description |
| --- | --- |
| `src` | Native code, public interfaces, and generated component adapters |
| `vendor` | Source snapshots and a lock file recording exact upstream versions |
| `docs` | Documentation pages, images, source extracts, and the shared WaLSAtools theme |
| `examples` | Original worked examples and their supplied data/products |
| `tests` | Checks appropriate to the library interfaces, methods, and distributions |

## Development Environment :material-language-python:

Use Python 3.10 or newer and an isolated environment. From a source checkout:

```bash
pip install -e '.[test,build]'
```

Install relevant optional extras for the component being changed. Follow the repository’s [contribution policy](https://github.com/WaLSAteam/WaLSAlib/blob/main/CONTRIBUTING.md) and retain scientific assumptions, unit conventions, and reproducible reference results with numerical changes.

## Validation

The build commands below use a POSIX shell (macOS, Linux, or Git Bash on Windows).

```bash
python tools/sync_upstreams.py --check
python -m pytest tests/release
release_dist=$(mktemp -d)
python -m build --outdir "$release_dist"
python -m twine check --strict "$release_dist"/*
python tools/check_dist.py "$release_dist"
```

Use a clean `dist/` directory when checking release artifacts. GPU and desktop workflows require checks on the target platform. Changes to package contents also require updates to the explicit package/module lists and source manifest.

## Editing Documents :material-file-document-edit:

Documentation is written in Markdown and built with MkDocs, using the same bundled theme, stylesheets, fonts, and page layout as WaLSAtools. Edit page sources under `docs/` and preview changes locally before submitting them. Use the shared theme and the WaLSAlib stylesheets for consistent page layouts.

See [Building the documentation](documentation.md) for the local build commands and the source-derived API/reference process. Notebook examples retain their original code, saved outputs, and provenance.

## Bundled Components and Releases

The runtime sources under `_vendor` are generated from pinned upstream snapshots. Use the [upstream maintenance guide](../upstream.md) to review and regenerate them, rather than editing only a generated copy. The [release guide](../release.md) documents distribution checks and publishing administration.
