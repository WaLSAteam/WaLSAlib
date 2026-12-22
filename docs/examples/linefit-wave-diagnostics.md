# Worked Example — LineFit: Wave diagnostics

Compare the wave-diagnostic products derived from the recovered velocity signals.

!!! walsa-example "Analysis and figure"

    The notebook loads the Figure 4 velocity caches, removes trends and tapers the ends of the signals, and uses WaLSAtools to calculate **Refined Global Wavelet Spectra (RGWS)**. It interpolates the results onto the period grid of the known input signal so that the different line-centre estimators can be compared.

![Saved output from Figure5.ipynb](../images/examples/linefit-wave-diagnostics-1.png)

## Running this example

Follow the [environment and input setup](frontiers.md), then open this notebook in VS Code, JupyterLab or another notebook editor and run it from `examples/LineFit_Frontiers/`. Review its configuration and output paths first.

??? note "Notebook notices"

    {{ notices:Figure5.ipynb }}

## Source Code

??? source-code "View Python code"

    {{ notebook:Figure5.ipynb }}

[Notebook: `Figure5.ipynb`](https://github.com/WaLSAteam/WaLSAlib/blob/main/examples/LineFit_Frontiers/Figure5.ipynb) · [Download notebook](source/linefit-wave-diagnostics.ipynb)
