# Bright-point tracking examples

From the repository root in your chosen Python environment:

```bash
pip install . ipykernel
```

**VS Code:** install the Python and Jupyter extensions, open either notebook below and choose **Select Kernel → Python Environments**. Select the environment where WaLSAlib is installed, then run the cells in order or choose **Run All**. Other notebook editors can use the same environment.

**JupyterLab:** also install `pip install jupyterlab`, then run `python -m jupyterlab examples/BrightPoints` from the repository root.

| Notebook | Inputs and measurements |
| --- | --- |
| [Sᴜɴʀɪꜱᴇ I tracking](Sunrise_I_tracking.ipynb) | Eleven real exposures in each of three diagnostics. Inspect the same target on the original and filtered images. Plot area, mean original intensity and plane-of-image speed. Select any included frame and optionally export the measurements. |
| [Synthetic bright-point recovery](Synthetic_bright_point_recovery.ipynb) | Add one known moving core to the real IMaX line-core sequence. Check the measured outline against the known footprint, including exposures with an existing solar peak. The same FITS excerpt supplies both examples. |

### Observations

The [compressed FITS sample](data/sunrise_i_frames32_42.fits.gz) contains original float32 pixel values for zero-based source frames 32–42 inclusive. The Python slices are `[32:43, 1200:1301, 450:551]` in `(time, y, x)` order. Each named image extension has shape `(11, 101, 101)`. The primary header records the cutout origin and adopted sampling. The nominal cadence follows from the duration of the full 49-exposure sequence. [Source filenames and SHA-256 checksums](data/provenance.json) · [Sᴜɴʀɪꜱᴇ funding acknowledgement](data/ACKNOWLEDGEMENT.md)

For the scientific method cite Jafarzadeh et al. (2013), A&A **549**, A116. [Method paper](https://doi.org/10.1051/0004-6361/201220089) · [WaLSAlib documentation](https://lib.WaLSA.tools/)
