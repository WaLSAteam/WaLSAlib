# PoreBoundary

PoreBoundary measures the outline of a feature in an intensity image or image sequence. It provides intensity-threshold extraction and frame-adaptive segmentation with target and neighbour search boxes. Both return boundary coordinates and a pixel mask for the selected feature.

## Trace a specified intensity level

Use `extract_boundary` when the edge is defined by a particular intensity threshold. For example, the following traces a dark feature at a threshold 25% of the way from the minimum to the maximum image intensity.

```python
from WaLSAlib import PoreBoundary

level = image.min() + 0.25 * (image.max() - image.min())
result = PoreBoundary.extract_boundary(
    image, threshold=level, foreground="dark", centroid="geometric",
)
boundary, mask = result.boundary, result.mask
```

The result contains the outline as an `(N, 2)` array of `(x, y)` pixel coordinates, a Boolean mask with the original image shape, the centre and the threshold. If the threshold is unknown, use `method="otsu"` or `method="met"` to estimate it. Specify `seed=(x, y)` to select a particular feature. For a sequence, pass `previous_mask` and `selection="overlap"` for each subsequent image.

## Measure one frame with adaptive contours

```python
from WaLSAlib import PoreBoundary

config = PoreBoundary.BoundaryConfig(
    core_boxes=((40, 60, 35, 55),),  # example box around the dark core
)
frame = PoreBoundary.segment(image, config)
boundary, mask = frame.boundary, frame.mask
```

Select the boxes and region from the actual image. Each box is `(xmin, xmax, ymin, ymax)`, with inclusive limits. The first box identifies the target; subsequent boxes identify neighbours to keep separate. Boxes must not overlap and must lie strictly inside the region of interest. The region is `(x_start, x_stop, y_start, y_stop)`, with exclusive stops.

Images use `[y, x]` indexing; returned vertices use `(x, y)` pixel-centre coordinates. Here is how to inspect the measured outline and area:

```python
import numpy as np
import matplotlib.pyplot as plt

outline = np.vstack((boundary, boundary[0]))
plt.imshow(image, origin="lower", cmap="gray")
plt.plot(outline[:, 0], outline[:, 1], color="cyan")
plt.show()

print(frame.metrics["area"], frame.metrics["perimeter"])
```

## Choose the contrast method

For continuum, G-band and Na I D₁ images, start with the default `contrast='percentile'`. Each frame is independently scaled between its first and 99th intensity percentiles and clipped to `[0, 1]`. Three-class Otsu thresholding initialises its dark region. A blend of 80% normalised intensity and 20% histogram-equalised intensity drives the morphological Chan–Vese contour. These are frame-adaptive intensity levels, not a fixed raw-intensity threshold.

For low-contrast images such as Ca II K, use a local background reference:

```python
from dataclasses import replace

low_contrast_config = replace(
    config, contrast='local',
    annulus_px=(25., 35.), core_radius_px=4.,
    core_threshold=0.25, core_support=0.40,
)
frame = PoreBoundary.segment(image, low_contrast_config)
```

A background plane `B` is fitted around the dark core in every frame. Its median intensity deficit `D` inside the core radius defines `J = 1 - (B - I)/D`: the core median is zero and the local background is one. The independent contour starts at `J < core_threshold` and stays within `J <= core_support`. This method uses no histogram equalisation. Choose the annulus to lie outside the core and entirely inside the image.

Both methods use marker-controlled watershed regions to keep the target separate from marked neighbours. The default contour sampling is twice native resolution, with 80 iterations and fixed evolution settings. Each result follows one connected outer contour, filling enclosed intensity islands where the watershed permits. By default an internal hole remaining after watershed clipping causes a failed measurement. Set `hole_policy="outer"` to measure the enclosing polygon and retain the segmented mask, with an `internal_hole` flag. The outline may enclose pixels excluded from the segmentation; inspect flags for enclosed companion markers.

| Setting | Default | Adjust for |
| --- | --- | --- |
| `percentiles` | `(1., 99.)` | Intensity range and outliers in percentile mode |
| `equalisation_weight` | `0.20` | Contribution of equalised intensity in percentile mode |
| `annulus_px`, `core_radius_px` | `(25., 35.)`, `4.` | Background and core scales in native pixels for local mode |
| `core_threshold`, `core_support` | `0.25`, `0.40` | Initial core and allowed support in local mode |
| `upscale`, `iterations` | `2`, `80` | Contour sampling and evolution; iterations must be even |
| `sigma_px`, `smoothing`, `lambda_inside` | `0.7`, `1`, `2.` | Image smoothing, contour smoothing and intensity fitting |

Use a separate configuration for each passband and inspect representative frames before measuring the full sequence. The [observed examples](examples/pore-boundaries.md) illustrate both contrast methods, and the [API reference](reference/poreboundary.md) lists all settings.

To reproduce the boundary measurements of Duckenfield et al. (2027, in prep.), use the following scikit-image version.

```bash
pip install scikit-image==0.25.1
```

Watershed partitions can differ between versions. Saved sequences record the numerical-library versions.

## Measure a sequence

```python
sequence = PoreBoundary.segment_sequence(
    cube, config, cadence_s=2.11, errors='record',
)
print(sequence.valid)
sequence.save('pore_boundaries.npz')
```

Cubes default to `(time, y, x)`. Supply the actual cadence in seconds. The dark-core position is reselected inside each search box for every frame. Fixed boxes must continue to contain their intended cores; choose their extent for the expected motion.

By default, registered neighbouring contours provide temporal consistency. Changes stay within `temporal_band_px=1.` native pixel of each independently measured contour and retain its watershed identity. Registration uses `registration_max_px=2.` and `registration_min_correlation=0.8`; rejected pairs do not contribute. Adjust these limits for the cadence, sampling and image motion.

Choose `registration_roi=(xmin, xmax, ymin, ymax)` to use a textured registration neighbourhood, with exclusive stops. For an enclosing polygon measured with `hole_policy="outer"`, `temporal_mask_source="outer"` uses the rasterised enclosing outline in the temporal distance calculation.

For isolated departures in area, enable `refit_area_departures=True`. A centred 11-frame median identifies departures above 15%. Registered neighbouring regions initialise a refit on the current image. The refit requires at least three registered neighbours without an area departure, and accepts a contour above `min_area_px2` if the fractional departure decreases by more than 0.02. Use `temporal_strength=0` to enable refits alone. Unresolved departures retain the existing contour and receive a quality flag.

### Persistent core tracking

For low-contrast data, fixed reference-image templates can help follow the same dark core:

```python
tracking = PoreBoundary.CoreTrackingConfig(
    centres=((55, 55),),           # example reference (x, y)
    patch_half_widths=(9,),        # one half-width per core
)
tracked_config = replace(
    low_contrast_config, core_tracking=tracking,
    temporal_method="propagate", hole_policy="outer",
)
sequence = PoreBoundary.segment_sequence(cube, tracked_config, cadence_s=2.11)
```

Template matching requires a usable first image and uses a bounded search region, with a five-frame median of the measured positions by default. The propagated method registers the preceding contour and evolves it on the current image for 40 iterations, limiting displacement to `temporal_band_px`. Current watershed identity and contrast constrain new growth, while the retained interior can include previously dark pixels. If registration is rejected, the contour is reinitialised on the current image and flagged. Inspect template correlations, registration, topology connections, image-prior disagreement and retained pixels outside the current partition. In symmetric mode, the templates identify companion cores during optional area refits.

Contour regularisation and area refits can reduce genuine rapid variations. Use `temporal=False` to disable both. Set `median_window=1` in `CoreTrackingConfig` to disable median filtering of tracked positions. With `errors='record'`, failed frames remain as gaps with explanatory messages.

To obtain a boundary sequence and the area time series:

```python
boundaries = [f.boundary if f is not None else None for f in sequence.frames]
areas = [f.metrics["area"] if f is not None else np.nan for f in sequence.frames]
plt.plot(sequence.elapsed_s, areas)
plt.xlabel("Time (s)")
plt.ylabel("Area (pixels squared)")
plt.show()
```

## Convert boundaries to a radial signal

The radius of a boundary as a function of angle and time, `r(θ, t)`, can be used for oscillation and mode analysis. Pass a measured sequence directly to `radial_signal`, or supply a list of ordered `(x, y)` boundary arrays from intensity-threshold extraction. A single measured outline is also supported.

```python
radial = PoreBoundary.radial_signal(
    sequence, n_angles=360, centre="mean_centroid",
    spacing=1.0, errors="record",
)
r = radial.radii  # shape (time, angle)
theta = radial.angles_rad  # radians

plt.pcolormesh(np.rad2deg(theta), radial.times_s, r, shading="auto")
plt.xlabel("Angle (degrees)")
plt.ylabel("Time (s)")
plt.colorbar(label="Radius (pixels)")
plt.show()
```

Choose a reference centre appropriate to the motion being measured. The default `mean_centroid` uses one common centre for all frames, retaining displacement relative to that centre. `frame_centroid` follows the centre of each frame to measure shape changes relative to its own position. `mean_vertices` uses a common mean of equally densified boundary vertices. A supplied `(x, y)` pair fixes the centre, and an `(Nframes, 2)` array specifies a centre for each frame.

| Setting | Meaning |
| --- | --- |
| `n_angles=360` | Number of uniform angular samples over one revolution |
| `angles_rad` | An optional increasing array of specified angles in radians; overrides the uniform grid |
| `endpoint=False` | Set True to include both 0 and 2π in the uniform grid |
| `spacing=1.0` | Coordinate conversion, scalar or `(sx, sy)`; set to the physical size of a pixel for calibrated distances |
| `method='exact'` | Sample the measured polygon using ray/edge intersections; `'linear'` interpolates the vertex radii in angle |
| `multiple='raise'` | With exact sampling, choose `'inner'` or `'outer'` explicitly when a ray crosses the outline several times |
| `densify_points=None` | Optional common vertex count including closure; subdivision follows the original edges. `mean_vertices` uses the largest vertex count by default |
| `times_s=None` | Specify time samples for a list of boundaries; a PoreSequence provides elapsed times |

Coordinates must form ordered simple polygons, and the centre must lie inside the boundary. An irregular outline can have several intersections along a ray. Inspect `radial.intersection_counts` and `radial.valid`; use `errors='record'` to retain failed frames as NaN. Linear angular interpolation requires one radius per angle. The signal can be supplied to wave analysis routines after any scientific preprocessing appropriate to the observation.

## Inspect the results

Each frame contains the boundary, pixel mask, shape measurements, diagnostics and quality flags. Plot the contour over the original image, especially where flags indicate contact with a partition, a core near its search-box edge or an abrupt area change.

Polygon area is in native pixel squared and perimeter in native pixels. Convert to physical units using the observational calibration. The fitted-ellipse eccentricity describes elongation; the intensity contour itself is not a direct measurement of a magnetic-flux surface.

Save a visual check with:

```python
PoreBoundary.boundary_movie(cube, sequence, 'pore_boundary.gif', fps=15)
```

GIF export uses Pillow. MP4 export additionally needs an installed FFmpeg executable.

Methods: Duckenfield et al. (2027, in prep.); [Otsu (1979)](https://doi.org/10.1109/TSMC.1979.4310076); [Chan & Vese (2001)](https://doi.org/10.1109/83.902291); [Márquez-Neila et al. (2014)](https://doi.org/10.1109/TPAMI.2013.106).
