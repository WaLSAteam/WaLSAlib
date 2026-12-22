# Python API reference

```python
from WaLSAlib import LineFit, SoFT, SoFTg, BrightPoints, PoreBoundary, ConvexHull
```

| Interface | Kind | Reference |
| --- | --- | --- |
| `LineFit` / `linefit` | Spectral fitting callable | [Arguments, defaults, and profile helpers](linefit.md) |
| `SoFT` | Lazy namespace for tracking routines | [Detection, identification, tracking, association](soft.md) |
| `SoFTg` | Lazy namespace for segmentation and optional ML modules | [Segmentation, models, and workflow helpers](softg.md) |
| `BrightPoints` | Lazy namespace for compact-feature measurements | [Detection, linking, association and photometry](brightpoints.md) |
| `PoreBoundary` | Boundary extraction and analysis | [Configuration, boundary measurements, radial signals and movie export](poreboundary.md) |
| `ConvexHull` | Geometry namespace | [Boundaries, hulls and MAC](convexhull.md) |
| `ConvexHull.solve_eigenfunctions` | Sparse Dirichlet solver | [Grid construction and eigenfunctions](eigenfunctions.md) |

The parameter tables are generated from the Python source. The module guides explain units, outputs, and parameter selection.

The root public names accept any capitalisation. Dotted module imports and keyword arguments use their documented spelling.

The reference covers the public entry points and selected underlying helpers. Further implementation details are available in the linked source files.
