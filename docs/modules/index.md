# WaLSAlib

Choose the workflow appropriate to the measurement you need. All public interfaces are available from the same Python package:

```python
from WaLSAlib import LineFit, SoFT, SoFTg
```

| Module | Starting data | Products and documentation |
| --- | --- | --- |
| [LineFit](linefit/index.md) | A spectrum or stack of spectra | Fitted line centres, LOS velocities, and line-core intensities |
| [SoFT](soft/index.md) | Signed images or a FITS sequence | Feature detections, associated labels, and property sequences |
| [SoFTg](softg/index.md) | Continuum-intensity images | Granule labels and lane skeletons; optional model training/prediction |

The module guides explain preparation, parameters, and interpretation. [Worked examples](../examples/index.md) show the repository workflows, while [Main Routines](../reference/index.md) provides the exact interfaces and defaults.

Before processing observations, check [data shapes and physical units](../getting-started/data-and-units.md), inspect intermediate products, and compare a representative subset against reference measurements.
