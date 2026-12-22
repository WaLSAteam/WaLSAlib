<div style="display: block; margin-bottom: 20px;">
    <img align="left" src="https://raw.githubusercontent.com/WaLSAteam/WaLSAlib/main/docs/images/WaLSAlib_logo.svg" alt="WaLSAlib" width="400" height="auto">
</div>

<br><br><br>

# WaLSAlib &ndash; WaLSA Library of Auxiliary Routines
<p align="left">
    <a href="#"><img src="https://img.shields.io/badge/WaLSAlib-v2.0.0-0066cc"></a>
    <a href="https://WaLSA.team/" target="_blank"><img src="https://img.shields.io/badge/powered%20by-WaLSA%20Team-000d1a"></a>
    <a href="#"><img src="https://img.shields.io/badge/license-Apache%202.0%20%2B%20GPLv3-green"></a>
    <a href="https://doi.org/10.5281/zenodo.23043078"><img src="https://img.shields.io/badge/DOI-10.5281%2Fzenodo.23043078-blue.svg" alt="DOI"></a>
    <a href="https://pypi.org/project/WaLSAlib/"><img src="https://img.shields.io/pypi/v/WaLSAlib.svg?v=1" alt="PyPI Latest Release"></a>
</p>

**WaLSAlib** is a companion repository to [**WaLSAtools**](https://github.com/WaLSAteam/WaLSAtools), collecting practical workflow routines developed within the WaLSA Team to prepare *analysis-ready* products and time series for wave/oscillation studies (and related diagnostics). The focus here is on upstream and auxiliary steps that often sit between calibrated observations and the actual wave analysis.

WaLSAlib and its LineFit module are introduced in [Jafarzadeh et al. (2026)](https://doi.org/10.3389/fspas.2026.1843842), *Frontiers in Astronomy and Space Sciences*.

---

⭐ **If you find WaLSAlib useful**, please consider giving it a star (click the ⭐ at the top right of this page).  
It helps others discover the project and supports the growth of an open, cross-disciplinary wave analysis community.

🔔 To stay updated on new releases and features, click **“Watch → Custom → Releases”** at the top of the page.

---

## Scope and philosophy
Many routines in WaLSAlib are motivated by (and initially developed for) **Solar Physics** use cases — e.g., spectroscopy/spectro-polarimetry and time-series imaging — although they may be useful more broadly.

## Included modules

- **LineFit**: adaptive multi-line spectral fitting, line-core intensities, and LOS velocities.
- **SoFT**: solar (magnetic) feature detection, association, and tabulation, maintained independently at [mib-unitn/SoFT](https://github.com/mib-unitn/SoFT).
- **SoFTg**: classical granule segmentation and lightweight UNet++ training/inference pipelines for custom datasets, maintained independently at [mib-unitn/SoFTg](https://github.com/mib-unitn/SoFTg).
- **BrightPoints**: compact bright-point identification, conservative tracking, cross-diagnostic association and photometry; see the [module guide](https://lib.WaLSA.tools/modules/brightpoints/).
- **PoreBoundary**: intensity-threshold boundaries, frame-adaptive active contours and radial boundary signals; see the [guide](https://lib.WaLSA.tools/pore_boundary/).
- **ConvexHull**: threshold-defined boundaries, convex geometry and modal comparisons; see the [guide](https://lib.WaLSA.tools/convex_hull/).
- **Python eigenfunctions**: sparse Dirichlet domain eigenfunctions and original/convex comparisons through `ConvexHull`; see the [guide](https://lib.WaLSA.tools/eigenfunctions/).

Additional routines and modules will be added in future releases.

SoFT and SoFTg are bundled with WaLSAlib. See [upstream components](https://github.com/WaLSAteam/WaLSAlib/blob/main/docs/upstream.md) for source versions and maintenance instructions.

## Relationship to WaLSAtools
- **WaLSAlib**: spectral fitting, intensity and magnetic feature tracking, granule segmentation, boundary geometry and geometric eigenfunctions
- **WaLSAtools**: wave and oscillation analysis methods (FFT/Welch, wavelets, cross-spectra, significance, etc.)

## **Documentation**

<a href="https://lib.WaLSA.tools/" target="_blank"><img align="right" src="https://raw.githubusercontent.com/WaLSAteam/WaLSAlib/main/docs/images/misc/WaLSAlib_documentation_screenshot.png" alt="WaLSAlib Documentation" width="485" height="auto" /></a>

Complete documentation, including installation guides, module descriptions, and worked examples, is available online:

**[WaLSAlib Documentation](https://lib.WaLSA.tools/)**

The documentation includes:

- Step-by-step installation instructions.
- Module guides and Python API references.
- Worked examples from the source repositories.

<br clear="right">

## Installation

Python 3.10 or newer is required. Install the package with:

```bash
pip install WaLSAlib
```

To install from a source checkout:

```bash
pip install .
# For development:
pip install -e '.[test,build]'
```

A standard installation includes LineFit, SoFT, SoFTg, BrightPoints, PoreBoundary and ConvexHull with their analysis dependencies. SoFTg neural-network workflows use the optional `softg` extra.

Documentation and API guides are available at [https://lib.WaLSA.tools/](https://lib.WaLSA.tools/).

## Quick start

```python
from WaLSAlib import LineFit, SoFT, SoFTg, BrightPoints, PoreBoundary, ConvexHull
```

The public names accept any capitalisation, for example:

```python
from WaLSAlib import Linefit, soft, softg
```

These aliases refer to the same fitting function and tracking namespaces. The package name is `WaLSAlib`; dotted submodule imports and function argument names follow their documented spelling.

### Interactive calling guide

```python
from WaLSAlib import guide
guide()
```

Choose a module and task to see calling examples, inputs, defaults and outputs. Terminal menus work with the standard installation; notebook dropdowns use `pip install 'WaLSAlib[guide]'`. See the [interactive guide](https://lib.WaLSA.tools/getting-started/interactive-guide/).

### Spectral line fitting

`LineFit` accepts a spectrum or a sequence of spectra, a wavelength axis, rest wavelengths, and line labels:

```python
velocity, intensity = LineFit(
    spectra,
    wavelengths=wavelengths,
    refwavelength=rest_wavelengths,
    element=line_labels,
)
```

Wavelengths are expressed in nm and velocities in km/s. `linefit` is also available as an alias for `LineFit`. See the [LineFit examples](https://github.com/WaLSAteam/WaLSAlib/tree/main/examples/LineFit_Frontiers) for data preparation, fitting, and analysis workflows.

### Solar feature tracking

For a two-dimensional magnetogram, specify a detection threshold in the image's intensity units:

```python
labels = SoFT.detection(magnetogram, l_thr=20, sign="pos")
labels = SoFT.identification(labels, min_size=4)
```

`SoFT.track_all(...)` runs detection, association, and tabulation on a FITS sequence. Supply a dedicated working directory containing `00-data/`, with a trailing path separator. Each run replaces the contents of `01-mask/`, `02-id/`, and `03-assoc/`. Optional SunPy and EMD analysis functions are available through `SoFT.extras`.

### Granule segmentation

For a two-dimensional continuum image, specify the plate scale in km per pixel:

```python
granules, seeds, skeleton = SoFTg.segment_solar_granules(
    continuum_image, plate_scale=50
)
```

The UNet++ workflows use user-supplied training data and model checkpoints. Install the `softg` extra to access `SoFTg.model`, `SoFTg.predict`, and `SoFTg.train`:

```bash
pip install 'WaLSAlib[softg]'
python -m WaLSAlib._vendor.softg.train --help
python -m WaLSAlib._vendor.softg.predict --help
```

### Bright-point tracking

Import BrightPoints and analyse an intensity sequence:

```python
from WaLSAlib import BrightPoints

result = BrightPoints.analyse(
    intensity_cube, times_s=exposure_times_s, pixel_size_km=pixel_size_km
)
```

Follow the [Sᴜɴʀɪꜱᴇ I example](https://lib.WaLSA.tools/examples/brightpoints-observation/), prepared by Luke Smith (QUB, MSc project), to measure a feature in three diagnostics. The notebook and its data excerpt are in `examples/BrightPoints/`.

The [BrightPoints synthetic recovery notebook](https://lib.WaLSA.tools/examples/brightpoints-injection/) measures footprint recovery for a known source added to an observed solar background.

### Pore-boundary identification

```python
from WaLSAlib import PoreBoundary

config = PoreBoundary.BoundaryConfig(core_boxes=((40, 60, 35, 55),))
frame = PoreBoundary.segment(image, config)
boundary, mask = frame.boundary, frame.mask
```

Choose the target box from your image. For intensity-threshold contours, use `PoreBoundary.extract_boundary`. `PoreBoundary.radial_signal` converts boundary sequences into radius as a function of angle and time. See the [PoreBoundary guide](https://lib.WaLSA.tools/pore_boundary/) for both extraction methods and sequence analysis.

### Convex geometry and eigenfunctions

```python
from WaLSAlib import ConvexHull

hull = ConvexHull.get_convex_hull(boundary)
comparison = ConvexHull.compare_eigenfunctions(boundary, n_modes=5)
```

The [pore examples](https://lib.WaLSA.tools/examples/pore-boundaries/) show boundary extraction, hull geometry and eigenfunction comparisons. See the [citation page](https://lib.WaLSA.tools/about/citation/) for method references.

## Contributing

See [CONTRIBUTING.md](https://github.com/WaLSAteam/WaLSAlib/blob/main/CONTRIBUTING.md) for development and validation requirements, and the [release guide](https://github.com/WaLSAteam/WaLSAlib/blob/main/docs/release.md) for publishing instructions.

## Citation

The primary reference for WaLSAlib and LineFit is:

Jafarzadeh, S., Jess, D. B., Stangalini, M., et al. (2026). *Frontiers in Astronomy and Space Sciences*, **13**, 1843842. [doi:10.3389/fspas.2026.1843842](https://doi.org/10.3389/fspas.2026.1843842).

Please cite this paper when using WaLSAlib or LineFit in research. The software archive is available on [Zenodo](https://doi.org/10.5281/zenodo.23043078).

For analyses using SoFT, also cite [Berretti et al. (2025)](https://doi.org/10.1051/0004-6361/202452665). For SoFTg, cite Berretti et al. (2026); see the [upstream project](https://github.com/mib-unitn/SoFTg) for bibliographic details.

## Licence

WaLSAlib code is licensed under Apache-2.0 (see LICENSE). SoFT and SoFTg are licensed under GPLv3. **The combined distribution must be redistributed in compliance with GPLv3**, while retaining the Apache notices for the native code. The SPDX expression `Apache-2.0 AND GPL-3.0-only` records both sets of obligations; it is not a choice of licences. See [THIRD_PARTY_NOTICES.md](https://github.com/WaLSAteam/WaLSAlib/blob/main/THIRD_PARTY_NOTICES.md) for provenance and adaptation details.
