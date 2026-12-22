# Worked Example — LineFit: Spectral line fitting

Fit the selected spectrum and compare fitted spectral cores with the known centres.

!!! walsa-example "Analysis and figure"

    The notebook fits one spectrum using an asymmetric Voigt model and compares the fitted line centres with the known input centres. It specifies individual fitting windows, treats lines at indices 3 and 4 as a close pair, and tests line 5 for a split core. Indices start at zero.

![Saved output from Figure2.ipynb](../images/examples/linefit-fitting-1.png)

## Running this example

Follow the [environment and input setup](frontiers.md), then open this notebook in VS Code, JupyterLab or another notebook editor and run it from `examples/LineFit_Frontiers/`. Review its configuration and output paths first.

??? note "Notebook notices"

    {{ notices:Figure2.ipynb }}

## Source Code

??? source-code "View Python code"

    {{ notebook:Figure2.ipynb }}

[Notebook: `Figure2.ipynb`](https://github.com/WaLSAteam/WaLSAlib/blob/main/examples/LineFit_Frontiers/Figure2.ipynb) · [Download notebook](source/linefit-fitting.ipynb)
