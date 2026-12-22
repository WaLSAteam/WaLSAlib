# Synthetic bright-point recovery on a measured solar background

Track a moving synthetic bright point in the observed IMaX line-core sequence. The figure shows the original background, the image with the added source, and the tracker’s measured outline. The table gives agreement with the known footprint and flags overlap with an observed brightening. [Synthetic recovery notebook](https://github.com/WaLSAteam/WaLSAlib/blob/main/examples/BrightPoints/Synthetic_bright_point_recovery.ipynb)

Both notebooks use the same FITS excerpt. [Sᴜɴʀɪꜱᴇ funding acknowledgement](https://github.com/WaLSAteam/WaLSAlib/blob/main/examples/BrightPoints/data/ACKNOWLEDGEMENT.md)

## Run the notebook

From the repository root in your chosen Python environment:

```bash
pip install . ipykernel
```

**VS Code:** install its Python and Jupyter extensions, open a notebook from `examples/BrightPoints/` and choose **Select Kernel → Python Environments**. Select the environment where you installed WaLSAlib, then run the cells in order or choose **Run All**. Other notebook editors can use the same environment.

**JupyterLab:** launch from the repository root with:

```bash
pip install jupyterlab
cd examples/BrightPoints
python -m jupyterlab
```

Open `Synthetic_bright_point_recovery.ipynb`. At source frame 37 the displayed footprint IoU is approximately 0.95 for this injection and detector configuration. The observed background already contains a brightening at the injection site, so the contour can include intensity from both sources. The agreement depends on the injected source shape and the observed background.

## Saved figures

![Observed background, injected source and measured core](../images/examples/brightpoints-recovery-1.png)

??? note "Notebook method and measurement definitions"

    {{ notices:Synthetic_bright_point_recovery.ipynb }}

??? example "Complete notebook code"

    {{ notebook:Synthetic_bright_point_recovery.ipynb }}

[Download notebook](source/brightpoints-recovery.ipynb) · [API and measurement definitions](../reference/brightpoints.md)
