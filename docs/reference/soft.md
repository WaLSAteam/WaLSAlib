# SoFT reference

```python
from WaLSAlib import SoFT
```

The core is loaded when a routine is accessed. Full underlying access is available through `SoFT.core`; optional helpers through `SoFT.extras` after installing the `soft-extras` extra.

## Detect features

{{ api:SoFT.detection }}

Returns a signed label array with the image shape. Use `"pos"`, `"neg"`, or `"both"` for `sign`.

## Filter by size

{{ api:SoFT.identification }}

Returns labels with clumps smaller than `min_size` pixels removed. Background is zero.

## Run the tracking pipeline

{{ api:SoFT.track_all }}

Returns `None`, writes FITS intermediates and `dataframe.json`, and replaces the run directory's output folders. The data path needs a trailing separator. Read [tracking](../modules/soft/tracking.md) before using it.

## Associate existing intermediates

{{ api:SoFT.associate }}

Associates intermediate ID products in the [SoFT working-directory layout](../modules/soft/tracking.md#prepare-a-dedicated-working-directory).

## Lower-level tabulation

{{ api:SoFT.tabulation_parallel }}

`files` contains associated-label FITS paths and `filesB` contains corresponding source paths. `l_thr` sets the centroid-weight threshold; the default `minliftime=4` is a frame count. `mb` is the optional progress-bar parent. The returned DataFrame is written by `track_all`; inspect [column meanings](../modules/soft/outputs.md) before physical interpretation.

## Optional helpers

Install `WaLSAlib[soft-extras]` before accessing `SoFT.extras`. These helpers include SunPy and EMD analysis utilities. Core detection and tracking use the base dependencies.
