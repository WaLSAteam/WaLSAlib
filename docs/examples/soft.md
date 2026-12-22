# Worked example — SoFT: Basic tracking

Create five small synthetic FITS images, track a moving bright feature and plot its measured trajectory with `WaLSAlib.SoFT`.

## Run the notebook

From the repository root in your chosen Python environment:

```bash
pip install . ipykernel
```

**VS Code:** install the Python and Jupyter extensions, open `examples/SoFT/Basic_tracking.ipynb` and choose **Select Kernel → Python Environments**. Select the environment used for installation, then run the cells in order or choose **Run All**. Other notebook editors can use the same environment.

**JupyterLab:** also install `pip install jupyterlab`, then run `python -m jupyterlab examples/SoFT` from the repository root.

The notebook creates five 100 × 100-pixel images with a Gaussian feature moving five pixels per coordinate per frame. Tracking uses a threshold of 20, a minimum size of 10 pixels and `dx=dt=1`. Input images, masks and `dataframe.json` are saved under the notebook’s `outputs/` directory.

## Saved figures

![Synthetic images](../images/examples/soft-basic-usage-1.png)

![Measured trajectory](../images/examples/soft-basic-usage-2.png)

The `X` and `Y` columns contain the feature positions across the sequence. See [FITS sequence tracking](../modules/soft/tracking.md) for input preparation and [outputs](../modules/soft/outputs.md) for column definitions. For observations, set the threshold, minimum size, pixel scale and cadence to suit the data.

??? note "Notebook instructions and attribution"

    {{ notices:Basic_tracking.ipynb }}

??? example "Notebook code"

    {{ notebook:Basic_tracking.ipynb }}

[Open notebook](https://github.com/WaLSAteam/WaLSAlib/blob/main/examples/SoFT/Basic_tracking.ipynb) · [Download notebook](source/soft-basic-usage.ipynb) · [GPLv3 licence](source/GPL-3.0.txt)

Based on the example by Michele Berretti and contributors. Cite [Berretti et al. (2025)](https://doi.org/10.1051/0004-6361/202452665) and WaLSAlib when using SoFT in research.
