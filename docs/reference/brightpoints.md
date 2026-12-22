# BrightPoints reference

```python
from WaLSAlib import BrightPoints as bp
```

## Analyse an image or intensity cube

```python
bp.analyse(
    cube, detection=bp.DetectionConfig(), linking=bp.LinkConfig(),
    times_s=None, pixel_size_km=None, origin=(0, 0), valid_mask=None,
    max_velocity_interval_s=None, temporal_refinement=True,
    area_ratio=1.5, position_radii=1.0, min_dip=0.10,
)
```

Pass a single `(y, x)` image or a `(time, y, x)` cube. A single image is returned as frame 0 in a `TrackingResult`, with shape `(1, y, x)`. Configuration objects are immutable. Construct a `DetectionConfig` and `LinkConfig` for each diagnostic or pass overrides using `dataclasses.replace`. See the [module guide](../modules/brightpoints/index.md) for units, parameter selection and assumptions.

| Member | Interpretation |
| --- | --- |
| `detections`, `masks` | All measured candidates, including shape or edge rejections. Integer `detection_id` indexes a flattened pixel-index array for its frame. |
| `tracks` | Assigned measurements. `tracklet_id` groups consecutive samples. `track_id` uses accepted identity links. `hypothesis_id` may span a tentative encounter. |
| `links`, `events` | Proposed endpoint links with `identity_accepted` and status, and contested observations with frame, detection ID and reason. |
| `summary` | One row per track with sample count, observed span, missing frames and mean properties. |
| `shape`, `origin`, `provenance` | Input cube dimensions, cutout offset, configuration, timing, spatial calibration and measurement definitions. |
| `label_image(frame, assigned_only=False)` | Cutout-sized integer map. Zero is background. Every positive value is a detection ID plus one. |

### Temporal refinement and quality flags

On sequences of at least three frames, `temporal_refinement=True` enables inspection of eligible cores with a consecutive observation on each side. A core is inspected when its area reaches `area_ratio` times the neighbouring median or its centre shifts by at least `position_radii` equivalent radii of that median area from the position interpolated between adjacent exposures. `min_dip` sets the required fractional drop from the weaker peak to the saddle between the peaks. The [complete signature](#complete-analysis-signature) lists the defaults and valid ranges.

When refinement is enabled, `detections` and `tracks` have a `temporal_status` column:

| Status | Meaning |
| --- | --- |
| `unchecked` | No eligible observation on each side within the same consecutive track. |
| `unchanged` | The measured area and position did not trigger inspection. |
| `review` | The original measurement was retained because the split or its relinked assignment was not supported. |
| `split` | The boundary and photometry were remeasured on a separated component and its track assignment was verified. |
| `ambiguous` | The detection remains visible in `detections` and is excluded from `tracks`. See `events` for its rejection reason. |

`area_ratio_before` and `offset_before_px` record the original area ratio and centre offset. `saddle_dip` records the measured fractional peak-to-saddle drop when available. The refinement pass and its columns are omitted for inputs shorter than three frames or when `temporal_refinement=False`. The `temporal_refinement` entry in `result.provenance` records whether the pass ran.

## Inspect filtering and segmentation

```python
bp.filter_frame(image, config, valid_mask=None)
```

Returns a `FilteredFrame` with smoothed intensity, background, residual, marker image, contrast score, valid mask and robust noise scale.

```python
bp.detect_frame(image, config=bp.DetectionConfig(), valid_mask=None)
```

Returns measurement records, one disjoint measured core per detection and the detection residual for one image. Each core is defined above its fitted local background; there is no contour-mode selection.

```python
bp.detect_sequence(cube, config=bp.DetectionConfig(), origin=(0, 0), valid_mask=None)
```

Returns a candidate table and per-detection masks for one cube.

```python
bp.link_sequence(detections, config=bp.LinkConfig(), times_s=None)
```

Returns assigned tracks, proposed gap links and excluded encounter events.

## Compare diagnostics

```python
bp.match_times(reference_times_s, diagnostic_times_s, max_offset_s)
```

Returns reference frame, paired diagnostic frame, signed time offset (diagnostic minus reference in seconds) and pairing status. Unmatched reference frames retain missing values.

```python
bp.select_counterpart(detections, anchor, reference_frame, seed_xy, config=bp.AssociationConfig(), unresolved_events=None)
```

Supply an anchor table with one `frame`, `x_px`, `y_px` and `area_px2` measurement per observed frame. Use a seed within six pixels of an eligible counterpart at the reference frame. Returns selected observations, frame decisions and an audit of candidate gates. An ineligible reference raises `ValueError`. The reference-frame margin is undefined because the seed constrains that frame.

```python
bp.associate_many(detections, anchors, requests, config=bp.AssociationConfig(), unresolved_events=None)
```

Supply anchor tracks with `track_id`. Each request row gives `anchor_track_id`, `reference_frame`, `seed_x_px` and `seed_y_px`. A mask shared by competing anchors is excluded for all claimants. The three returned tables identify each anchor.

## Measure properties and inspect selection effects

```python
bp.physical_properties(measurements, times_s, pixel_size_km, max_interval_s=None)
```

Supply one row per `(track_id, frame)`. Calibrated positions, core area, equivalent diameter and finite-difference velocities are appended. Shape-caution samples and the following velocity interval are excluded from velocity estimates. Radius of gyration uses the available covariance information and pixel scales.

```python
bp.summarise_tracks(measurements)
```

```python
bp.assess_tracks(tracks, min_samples=3, min_observed_span_s=None)
```

This optional support table gives strict sample counts and screening decisions. Choosing a minimum duration or number of samples changes the population of observable tracks.

```python
bp.boundary_sensitivity(image, seed_xy, config=bp.DetectionConfig(), fractions=(0.5, 0.6, 0.7), valid_mask=None)
```

Uses the same image-local seed at each fractional boundary and reports ambiguous or missing matches. The resulting range measures sensitivity to the boundary convention.

### Per-observation fields

| Fields | Definition |
| --- | --- |
| `area_px2`, `area_km2` | Number of accepted core pixels, and that count multiplied by the area of one pixel. |
| `min_I`, `peak_I`, `mean_I`, `median_I`, `sum_I` | Minimum, maximum, arithmetic mean, median and sum of original input intensities over the core. Input intensity units are preserved. |
| `raw_cog_x_px`, `raw_cog_y_px` | Original-intensity centre of gravity in full-field pixels. Undefined for signed weights or zero total weight. |
| `x_px`, `y_px` | Residual-intensity-weighted centre used by the linker. The cutout origin is included. |
| `eccentricity` | Binary-mask eccentricity in pixel coordinates, computed as √(1 − λmin/λmax) from the mask's unweighted central second moments. Zero describes equal principal moments and one describes a collinear mask. |
| `aspect_ratio`, `radius_px` | Axis ratio and radius of gyration from residual-intensity-weighted second moments. |
| `vx_km_s`, `vy_km_s`, `speed_km_s` | Plane-of-image velocity from consecutive accepted tracking centres and the supplied times and plate scales. The first sample and intervals spanning a gap are undefined. |

## Export and reload

```python
bp.save_result(result, directory, overwrite=False)
```

Writes five CSV tables, a compressed mask archive and JSON metadata with checksums. Choose a separate directory for each diagnostic. Save selected counterpart tables separately if needed.

```python
bp.load_result(directory)
```

Returns a reconstructed `TrackingResult` after checking the stored output hashes.

## Configuration defaults

The following signatures and defaults are generated directly from the source. Scales are in pixels unless an argument explicitly supplies physical units.

### DetectionConfig

{{ api:BrightPoints.DetectionConfig }}

### LinkConfig

{{ api:BrightPoints.LinkConfig }}

### AssociationConfig

{{ api:BrightPoints.AssociationConfig }}

## Complete analysis signature

{{ api:BrightPoints.analyse }}

## Result fields

{{ api:BrightPoints.TrackingResult }}
