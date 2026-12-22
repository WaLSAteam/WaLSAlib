# Track a moving feature with SoFT

Create five small synthetic FITS images, track a bright Gaussian feature and plot its trajectory. Run the cells in order. Results are saved in `outputs/` beside this notebook.

Based on the SoFT example by Michele Berretti and contributors, distributed under GNU GPL v3. [Original example](https://github.com/mib-unitn/SoFT/blob/4de0a50844a655f427a7f9791e12ce32c953e6c4/examples/plot_basic_usage.py) · [Licence](../../docs/examples/source/GPL-3.0.txt).

For research using this method, cite [Berretti et al. (2025)](https://doi.org/10.1051/0004-6361/202452665) and WaLSAlib.

## Create the image sequence

The feature moves five pixels in each coordinate per frame. Its Gaussian width is 5 pixels, amplitude 100 and noise standard deviation 5. A fixed random seed makes the example reproducible.

## Track the feature

Use a threshold of 20 and a minimum size of 10 pixels. The sampling is one spatial unit per pixel and one time unit per frame; set these to the calibrated values for observations. Rerunning the cell replaces tracking outputs in this example’s output directory.

## Plot the measured trajectory

Each row contains one track, with its positions stored as coordinate sequences. The dotted line shows the known input path.
