# Worked Example — LineFit: Synthetic spectral testbed

Generate a near-ultraviolet (near-UV) spectral sequence with known line centres and velocities for testing fitting methods.

!!! walsa-example "Analysis and figure"

    The testbed contains ten synthetic spectral lines with time-dependent profiles and velocities. The notebook generates the spectra, wavelength and time axes, rest wavelengths, and true line centres.

## Synthetic spectrum

The synthetic near-UV spectrum at the first time step.

![Synthetic near-UV spectrum](../images/examples/linefit-testbed-1.png)

## Prescribed velocities

Prescribed LOS-velocity time series for the ten synthetic lines, indexed 0–9.

![Prescribed LOS velocities for synthetic lines 0–9](../images/examples/linefit-testbed-2.png)

## Running this example

Follow the [environment and input setup](frontiers.md), then open this notebook in VS Code, JupyterLab or another notebook editor and run it from `examples/LineFit_Frontiers/`. Review its configuration and output paths first.

??? note "Notebook notices"

    {{ notices:Generate_synthetic_data.ipynb }}

## Source Code

??? source-code "View Python code"

    {{ notebook:Generate_synthetic_data.ipynb }}

[Notebook: `Generate_synthetic_data.ipynb`](https://github.com/WaLSAteam/WaLSAlib/blob/main/examples/LineFit_Frontiers/Generate_synthetic_data.ipynb) · [Download notebook](source/linefit-testbed.ipynb)
