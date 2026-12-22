---
navigation_index: true
---

# ConvexHull

ConvexHull measures a feature’s outline, constructs its convex hull and compares geometric eigenfunctions. A convex hull is the smallest convex polygon enclosing the measured boundary.

Install with `pip install WaLSAlib`, then import:

```python
from WaLSAlib import ConvexHull
```

## Start with a boundary

Supply ordered vertices as an `(n, 2)` array of `(x, y)` coordinates:

```python
import numpy as np

boundary = np.array([[0, 0], [3, 0], [3, 1], [1, 1], [1, 3], [0, 3]])
hull = ConvexHull.get_convex_hull(boundary)
metrics = ConvexHull.get_bdry_parameters(boundary)
print(metrics['area'], metrics['solidity'])
```

The boundary must describe one simple outer outline. Use [PoreBoundary](pore_boundary.md) to measure an outline from image intensities with an active contour.

## Start with an image

`analyse_image` finds an intensity contour and calculates its hull and shape measurements:

```python
result = ConvexHull.analyse_image(
    image, seed=(x_pixel, y_pixel), method='met', n_samples=180,
)
frame = result.frames[0]
boundary, hull = frame.original.boundary, frame.hull
```

Choose a seed inside the target. The default minimum-error threshold (`method='met'`) separates dark and bright intensity populations; `method='otsu'` is an alternative. Supply `threshold` directly when a fixed intensity level is appropriate. Use `bins` or `bin_width` to control the histogram when threshold estimation fails.

For image sequences, arrays default to `(time, y, x)`. Tracking selects the next contour by overlap. With `errors='record'`, failed measurements remain in the result as gaps. Check `result.valid` and inspect contours near mergers or splits.

## Coordinates and measurements

Images use `[y, x]` indexing; vertices use `(x, y)`, with integer coordinates at pixel centres. Polygon area and perimeter follow the subpixel outline, so polygon area can differ from a mask’s pixel count. Set `spacing=(sx, sy)` to express lengths and areas in calibrated units.

Common shape measurements are:

| Measurement | Meaning |
| --- | --- |
| `area`, `perimeter` | Size and length of the measured outline |
| `solidity` | Measured area divided by hull area |
| `circularity` | `4*pi*area/perimeter**2` |
| `area_excess_fraction` | Extra hull area divided by measured area |

`eccentricity` uses principal directions and boundary extents. Use `ellipse_eccentricity` for an ellipse fit; keep the estimator consistent across comparisons. Its default counts a repeated closing vertex once. Set `include_closing_sample=True` to preserve the repeated sample weight in a supplied closed contour.

## Boundary samples and eigenfunctions

Use `resample_boundary` for points spaced uniformly along the outline. `convex_boundary_radial` samples at equal angles about an interior centre. Angular and arc-length samples describe different locations; use exact hull vertices for geometric areas and solver domains.

The [eigenfunction guide](eigenfunctions.md) shows how to solve and compare the original and convex domains. The modal assurance criterion (MAC) measures spatial similarity between mode fields on the same grid, from zero to one.

See the [API reference](reference/convexhull.md) for all arguments and the [pore examples](examples/pore-boundaries.md) for worked analyses.

Methods: Duckenfield et al. (2027, in prep.); [Kittler & Illingworth (1986)](https://doi.org/10.1016/0031-3203(86)90030-0); [Otsu (1979)](https://doi.org/10.1109/TSMC.1979.4310076).
