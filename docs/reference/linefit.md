# LineFit reference

`from WaLSAlib import LineFit` exposes the `WaLSA_LineFit` callable. `linefit` is a root-level alias. Inputs and outputs are explained in the [workflow](../modules/linefit/workflow.md).

## LineFit

{{ api:LineFit }}

Returns `(velocity, intensity)` when `return_vlos_intensity=True` (the default), otherwise `None`. Both returned arrays have the full input sample count and one column per line. See [output semantics](../modules/linefit/outputs.md) for nearest-bin intensity, row selection, and file side effects.

## Symmetric Voigt profile

```python
from WaLSAlib.linefit.WaLSA_LineFit import voigt
```

{{ api:voigt }}

Evaluates the symmetric profile in inverted spectrum space. Use `fit_func="voigt"` to select this model through LineFit.

## Asymmetric Voigt profile

```python
from WaLSAlib.linefit.WaLSA_LineFit import asymmetric_voigt
```

{{ api:asymmetric_voigt }}

Uses separate effective wing broadening controlled by `alpha` and `red_asymmetry`. It is the default family selected by `fit_func="asymmetric_voigt"`.

## Coarse centre localisation

{{ api:coarse_centers_closepair_safe }}

Returns centre estimates in nm and their nearest wavelength indices. `close_pairs` contains zero-based line-index pairs. This is a lower-level helper; the public fitter invokes it through its coarse-centre controls.
