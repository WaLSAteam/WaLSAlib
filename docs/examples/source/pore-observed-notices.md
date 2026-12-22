# Observed pore boundaries

**Developed by:** WaLSA Team - Shahin Jafarzadeh et al.

Part of [WaLSAlib](https://github.com/WaLSAteam/WaLSAlib). **Notebook code licence:** [Apache License, Version 2.0](https://www.apache.org/licenses/LICENSE-2.0).

**Part of:** Duckenfield et al. (2027, in prep.)

**Methods:** Otsu (1979) [doi:10.1109/TSMC.1979.4310076](https://doi.org/10.1109/TSMC.1979.4310076); Chan & Vese (2001) [doi:10.1109/83.902291](https://doi.org/10.1109/83.902291); Márquez-Neila et al. (2014) [doi:10.1109/TPAMI.2013.106](https://doi.org/10.1109/TPAMI.2013.106).


Measure the G-band and Ca II K example frames. Run the cells from this notebook’s directory, using the environment where WaLSAlib is installed. See `data/README.md` for the frames and sampling.


## Explicit target and neighbour identity

Select the boxes and scales from each diagnostic. The G-band configuration uses percentile normalisation and a partial histogram-equalisation blend; the Ca II K configuration uses the local background plane. Both recalculate their intensity reference for each frame. Continuum and Na I D₁ images can use the percentile configuration as a starting point. See the [contrast settings](https://lib.WaLSA.tools/pore_boundary/#choose-the-contrast-method) for adjustable defaults.

The first box identifies the target and the remaining boxes identify neighbours. Each core must stay inside its box throughout a sequence.


## Image overlays and histogram coordinates

Yellow is the measured contour; cyan dashed is its exact convex hull. Histograms use percentile-normalised intensity for G-band and the core-relative local coordinate for Ca II K. The original intensities are shown on the left.

## Shape measurements and quality flags

Area and perimeter follow the polygon outline; eccentricity uses a fitted ellipse. Inspect flagged contours over the original image before using their measurements.


## Applying the same interface to a full time series

Supply a calibrated, cropped FITS cube with `(time, y, x)` ordering. The cell is disabled by default. G-band uses registered symmetric updates of the enclosing outline, while Ca II K uses persistent core templates and current-image contour evolution. The settings below match the image coordinates of the worked observations. Select appropriate core positions, regions, contrast settings and cadence for other data. Inspect quality flags and failed frames before analysing temporal variations.

To reproduce the boundary measurements of Duckenfield et al. (2027, in prep.), use `pip install scikit-image==0.25.1`. Watershed partitions can differ between versions.


## References

Duckenfield et al. (2027, in prep.); [Otsu (1979)](https://doi.org/10.1109/TSMC.1979.4310076); [Chan & Vese (2001)](https://doi.org/10.1109/83.902291); [Márquez-Neila et al. (2014)](https://doi.org/10.1109/TPAMI.2013.106).

