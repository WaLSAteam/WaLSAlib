# Introduction

**WaLSAlib** — the WaLSA Library of Auxiliary Routines — is a growing Python library developed within the [WaLSA Team](https://WaLSA.team/) for the analysis of solar observations. It provides practical methods for extracting physical measurements from spectra, images and time series. These measurements can be used to characterise features in the solar atmosphere and investigate their spatial and temporal evolution.

## What can I measure?

WaLSAlib brings together complementary modules for different kinds of observational data.

- **[LineFit](../modules/linefit/index.md)** fits spectral line profiles to estimate line centres, line-core intensities and line-of-sight velocities from Doppler shifts.
- **[SoFT](../modules/soft/index.md)** identifies and tracks features across image sequences, including magnetic elements in magnetograms. It measures their positions, sizes and motion over time.
- **[SoFTg](../modules/softg/index.md)** segments solar granules (bright convection cells) and the darker intergranular lanes between them.
- **[BrightPoints](../modules/brightpoints/index.md)** detects and tracks compact bright features in intensity images, measuring their outlines, brightness and plane-of-image motion.
- **[PoreBoundary](../pore_boundary.md)** identifies dark-feature outlines in images and sequences. It provides boundary coordinates, masks, shape measurements and radial boundary signals as functions of angle and time.
- **[ConvexHull](../convex_hull.md)** measures boundary geometry and constructs convex hulls, the smallest convex outlines enclosing the measured features. Its [eigenfunction routines](../eigenfunctions.md) calculate and compare spatial mode patterns on selected domains.

Each module can be used independently. For example, you can measure the boundary of a solar pore with PoreBoundary and study how its shape changes over time. If the geometry itself is of interest, ConvexHull can compare the measured domain with its convex hull and calculate the corresponding eigenfunctions.

## From observations to wave analysis

WaLSAlib is a companion to [WaLSAtools](https://WaLSA.tools/), which provides methods for studying waves and oscillations in measured signals. A typical analysis begins with calibrated spectra or images, identifies the relevant feature or quantity, and produces measurements such as a Doppler-velocity time series, a feature trajectory or a radial boundary signal. These can then be analysed for periodicities, spatial structure and wave behaviour using WaLSAtools.

The required preparation depends on the data. Check wavelength calibration for spectra, spatial registration and pixel scale for images, and the time sampling of a sequence. Choose analysis parameters appropriate to the observations and inspect representative results before interpreting them. See [data and units](data-and-units.md) for array shapes, coordinate conventions and physical units.

## Getting started

1. Follow [Installation](installation.md) to set up WaLSAlib in your Python environment.
2. Choose a [module](../modules/index.md) according to your data and the quantity you want to measure.
3. Try a [worked notebook](../examples/index.md) to become familiar with the inputs, parameters, outputs and visual checks.

The [interactive calling guide](interactive-guide.md) is available in a Python terminal or notebook. It displays the calling sequence, parameter defaults and examples of using the results for each routine.

```python
from WaLSAlib import guide
guide()
```

This documentation describes WaLSAlib **{{ version }}**. The library and its LineFit module were introduced in [Jafarzadeh et al. (2026)](https://doi.org/10.3389/fspas.2026.1843842). See [Citation](../about/citation.md) for the corresponding scientific references and [Development](../about/development.md) to contribute to the library.
