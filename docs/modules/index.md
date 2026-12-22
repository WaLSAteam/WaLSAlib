# WaLSAlib

Choose the workflow appropriate to the measurement you need. All public interfaces are available from the same Python package:

```python
from WaLSAlib import LineFit, SoFT, SoFTg, BrightPoints, PoreBoundary, ConvexHull
```

| Module | Starting data | Products and documentation |
| --- | --- | --- |
| [LineFit](linefit/index.md) | A spectrum or stack of spectra | Fitted line centres, LOS velocities, and line-core intensities |
| [SoFT](soft/index.md) | Signed images or a FITS sequence | Feature detections, associated labels, and property sequences |
| [SoFTg](softg/index.md) | Continuum-intensity images | Granule labels and lane skeletons; optional model training/prediction |
| [BrightPoints](brightpoints/index.md) | Co-registered intensity image sequences | Compact-feature masks, tracks, photometry and plane-of-image motion |
| [PoreBoundary](../pore_boundary.md) | Intensity images, image sequences or boundary coordinates | Boundary coordinates, pixel masks, shape measurements and radial time series |
| [ConvexHull](../convex_hull.md) | Intensity images or ordered polygons | Convex geometry, threshold boundaries and modal comparisons |
| [Python eigenfunctions](../eigenfunctions.md) | One or two ordered polygons | Geometric Dirichlet eigenfunctions and common-grid comparisons |

Use the [interactive calling guide](../getting-started/interactive-guide.md) in a terminal or notebook to browse tasks and parameter defaults.

The module guides explain preparation, parameters, and interpretation. [Worked examples](../examples/index.md) show the repository workflows, while [Main Routines](../reference/index.md) provides the exact interfaces and defaults.

Before processing observations, check [data shapes and physical units](../getting-started/data-and-units.md), inspect intermediate products, and compare a representative subset against reference measurements.
