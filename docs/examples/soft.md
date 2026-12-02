# Worked Example — SoFT: Basic usage

Track a feature moving across a sequence of synthetic images using `WaLSAlib.SoFT`.

The example generates five 100 × 100 pixel FITS images containing a Gaussian feature moving diagonally, adds Gaussian noise, and measures the feature’s trajectory.

!!! walsa-example "Tracking a moving feature"

    The feature has an amplitude of 100 and a Gaussian width of 5 pixels, and moves by five pixels in each coordinate per frame. The noise standard deviation is 5. Tracking uses a threshold of 20, a minimum size of 10 pixels, and `dx=dt=1`. The noise varies between runs.

## Run the example

Save the Python source below as `soft-basic-usage.py` and run it in a working directory:

```bash
python soft-basic-usage.py
```

The script imports the module with `from WaLSAlib import SoFT` and runs `SoFT.track_all`. It creates `temp_data/` with the input images, intermediate masks, and `dataframe.json`, then plots the tracked trajectory. Existing tracking outputs in that directory are replaced on each run.

The `X` and `Y` columns contain the feature positions across the sequence. See [FITS sequence tracking](../modules/soft/tracking.md) for input preparation and [outputs](../modules/soft/outputs.md) for the table’s column definitions. For observations, set the threshold, minimum size, pixel scale, and cadence to suit the data.

## Source Code

??? source-code "View Python code"

    {{ source:soft-basic-usage.py }}

[Download Python source](source/soft-basic-usage.py) · [Original SoFT example](https://github.com/mib-unitn/SoFT/blob/4de0a50844a655f427a7f9791e12ce32c953e6c4/examples/plot_basic_usage.py) · [GPLv3 license](source/GPL-3.0.txt)

Based on the example by Michele Berretti and contributors. Cite [Berretti et al. (2025)](https://doi.org/10.1051/0004-6361/202452665) and WaLSAlib when using SoFT in research.
