# Observed pore frames

`observed_frames.npz` contains G-band frames 592 and 864 and Ca II K frame 864. Frame indices are zero-based, and arrays use `(y, x)` indexing. Load with `numpy.load(path, allow_pickle=False)`.

The adopted spatial sampling is 0.115 arcsec/pixel and cadence is 2.11 seconds. Intensities retain their source units. `provenance.json` records the source files, frame indices and checksums.

`Gband_0864_reference_boundary.csv` contains the frame-864 boundary as `(x, y)` vertices. Use it with the observed-frame notebook to compare contours.

Reference: Duckenfield et al. (2027, in prep.), *Analysing the highly irregular boundaries of solar pores*.
