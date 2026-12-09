# Python API reference

```python
from WaLSAlib import LineFit, SoFT, SoFTg
```

| Interface | Kind | Reference |
| --- | --- | --- |
| `LineFit` / `linefit` | Spectral fitting callable | [Arguments, defaults, and profile helpers](linefit.md) |
| `SoFT` | Lazy namespace for tracking routines | [Detection, identification, tracking, association](soft.md) |
| `SoFTg` | Lazy namespace for segmentation and optional ML modules | [Segmentation, models, and workflow helpers](softg.md) |

The parameter tables are generated from the Python source. The module guides explain units, outputs, and parameter selection.

The three root public names accept any capitalisation in the current release. Dotted module imports and keyword arguments use their documented spelling.

The reference covers the public entry points and selected underlying helpers. Further implementation details are available in the linked source files.
