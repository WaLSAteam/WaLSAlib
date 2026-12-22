# Bright-point identification and tracking

BrightPoints measures compact intensity enhancements, follows them through time and matches features between co-registered diagnostics. Each detection has one measured core, with positions, intensity statistics, area and optional plane-of-image velocities.

## Start with an image or sequence

Install with `pip install WaLSAlib`, then run:

```python
from WaLSAlib import BrightPoints

result = BrightPoints.analyse(
    cube, times_s=exposure_times_s, pixel_size_km=scale_km_per_pixel,
)
```

Supply `cube` in `(time, y, x)` order, exposure times in seconds and the spatial scale in km/pixel. Analyse each diagnostic separately. Register images before comparing them, and use `origin=(x0, y0)` to keep positions in full-field coordinates. A Boolean `valid_mask` can mark usable pixels.

For a single `(y, x)` image, use `BrightPoints.analyse(image)` and inspect the contours with `result.label_image(0)`. For measurements and masks directly from the detector, use `BrightPoints.detect_frame(image)`.

Begin with the [Sᴜɴʀɪꜱᴇ I example](../../examples/brightpoints-observation.md), prepared by Luke Smith (QUB, MSc project), or the [synthetic recovery example](../../examples/brightpoints-injection.md).

## How a core is measured

Smoothing suppresses pixel-scale noise, and a broad background subtraction helps identify peaks. Watershed segmentation separates neighbouring peaks. A background is then fitted around each peak, and connected pixels above `core_fraction` of the peak excess form its measured core. Intensity statistics use the original pixels inside this contour.

The background sampling radius is selected automatically for each peak. Most analyses can use this default; `local_background_radius` provides an optional fixed radius in pixels.

Tracks join consecutive eligible detections and bridge short gaps when motion and appearance support the connection. On sequences of at least three frames, when an area or position change suggests a blend, `analyse` checks the image at a finer scale and uses watershed segmentation to separate resolved peaks. It keeps a revised core only when observations on both sides support the same track assignment. An isolated core can still expand freely. Ambiguous assignments leave gaps.

Inspect the `temporal_status` column alongside contour overlays, particularly for `split` and `review` measurements. Absolute detection accuracy requires independently labelled observations. See the [refinement settings and quality flags](../../reference/brightpoints.md#temporal-refinement-and-quality-flags).

## Choose settings for the observations

Construct `DetectionConfig` and `LinkConfig` to adjust the defaults:

| Setting | Practical choice |
| --- | --- |
| `noise_sigma`, `marker_sigma` | Gaussian smoothing scales in pixels; keep them below the expected core width |
| `background_sigma`, `background_width` | Background scales larger than a typical core; inspect residuals around bright ridges |
| `seed_score`, `prominence_noise` | Peak-selection thresholds; check weak features and empty regions |
| `core_fraction` | Default `0.60`; larger values produce smaller cores |
| `minimum_separation` | Minimum peak spacing in pixels |
| `max_step`, `max_gap` | Plausible motion per cadence and the maximum missing-frame gap |

Check settings again when the instrument, sampling, image resolution or noise changes. Area is sensitive to smoothing and the contour fraction. `boundary_sensitivity` compares measurements at several fractions.

## Results and units

`result.tracks` contains assigned measurements; `result.detections` includes all candidates. `events` describes rejected or contested observations, and `links` records proposed connections between track segments.

`x_px` and `y_px` are residual-weighted tracking centres. `raw_cog_x_px` and `raw_cog_y_px` are centres of gravity from the original intensity. `label_image(frame)` gives a pixel map; positive labels equal `detection_id + 1`, while track IDs are stored in the tables.

With spatial calibration and timestamps, results include area in km² and velocity in km/s. The scale can be a scalar or `(dx, dy)`. Velocity is measured between consecutive accepted centres and reported at the later time; gaps have undefined velocity. Original intensity units are retained.

For cross-diagnostic matching, select an anchor track and a counterpart seed at a common reference exposure, then use `select_counterpart`. Inspect `shape_caution` flags before including elongated counterparts in strict measurements. Intensity association alone does not establish magnetic connectivity or a formation height.

Save and reload a catalogue with `save_result` and `load_result`. See the [API reference](../../reference/brightpoints.md) for configuration defaults, table fields and all function arguments.

Methods: [Jafarzadeh et al. (2013)](https://doi.org/10.1051/0004-6361/201220089); [Crocker & Grier (1996)](https://doi.org/10.1006/jcis.1996.0217).
