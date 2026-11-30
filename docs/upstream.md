# Upstream components

WaLSAlib bundles selected sources from [SoFT](https://github.com/mib-unitn/SoFT) and [SoFTg](https://github.com/mib-unitn/SoFTg). Each component is pinned to a Git commit and distributed as ordinary source files, so package installation requires no Git checkout.

## Source layout

- `vendor/SoFT` and `vendor/SoFTg` contain the upstream source snapshots, licenses, and dependency declarations.
- `vendor/upstream-lock.json` records repository URLs, branches, commit IDs, selected paths, and SHA-256 hashes.
- `src/WaLSAlib/_vendor` contains the generated runtime packages.
- `WaLSAlib.SoFT` and `WaLSAlib.SoFTg` provide the public interfaces.

Package-relative imports isolate the bundled components from global module names such as `soft`, `utils`, `dataset`, and `model`. See [THIRD_PARTY_NOTICES.md](../THIRD_PARTY_NOTICES.md) for licenses and runtime adaptations.

## Updating sources

```bash
python tools/sync_upstreams.py --check   # verify snapshots and generated sources
python tools/sync_upstreams.py --update  # retrieve upstream sources and update pins
python tools/sync_upstreams.py           # regenerate runtime sources offline
```

The update command reads selected Git blobs into temporary repositories. Changes to licenses or import layouts require maintainer review. For new upstream files or dependencies, update the lock, adapters, dependency declarations, package lists, and source manifest.

The `upstream-sync.yml` workflow runs weekly or by manual dispatch. It validates candidate sources and distributions, then opens or updates a pull request from `upstream-sync`. Merging requires maintainer review. This branch is reserved for generated updates.

The workflow requires Actions PR creation to be enabled in repository settings and must be present on the default branch. GitHub may require approval for CI runs initiated by the workflow token. Configure branch protection and required checks to match the project's review policy.

## Validation

The release suite covers public imports, feature detection and size filtering, FITS sequence tracking through multiprocessing, granule segmentation, numerical parity with pinned sources, a UNet++ forward/backward pass, command-line entry points, and distribution contents.

Evaluate algorithm updates against reference observations and instrument-specific metrics before acceptance. Model performance depends on training data, checkpoints, preprocessing, and observing conditions.

## Additional components

Each component requires source provenance, license and dependency information, public interfaces, documentation, and tests. Imported components also need pinned source files and reproducible package adaptations. Add distribution entries to the package/module lists, source manifest, and artifact checks.
