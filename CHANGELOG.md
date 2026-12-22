# Changelog

## 2.0.0

- Interactive terminal and notebook calling guide with inputs, defaults, outputs and documentation links.
- ConvexHull and PoreBoundary routines for intensity-threshold boundaries, adaptive contour extraction and shape measurements. Radial boundary signals with adjustable angular sampling, reference centres and coordinate calibration.
- Registered contour propagation with persistent core templates, optional local area refits, and outer-outline measurements with topology quality flags.
- Native Python Dirichlet eigenfunctions, common-grid modal comparisons, raster-derived domain tracing and independent reference checks.
- Synthetic and observational pore notebooks, method guides and API references.
- BrightPoints synthetic recovery notebook on an observed solar background.
- BrightPoints: compact intensity-feature detection, conservative temporal tracking, cross-diagnostic association and photometry.
- BrightPoints accepts single images and image sequences. On sequences with at least three frames, it checks candidate blends against adjacent exposures, remeasures supported contours and flags ambiguous assignments. Detection and linking use less memory on large fields.
- Sᴜɴʀɪꜱᴇ I observational example covering source frames 32–42 in three diagnostics, with sample provenance and acknowledgement.

## 1.1.1

- Case-insensitive public imports for LineFit, SoFT, and SoFTg.
- Author name and email in package metadata.
- Release-tag validation against the current main commit and distribution metadata checks.

## 1.1.0

- Public imports for `LineFit`, `SoFT`, and `SoFTg`, with `linefit` as a callable alias.
- Solar feature tracking and granule segmentation from pinned SoFT and SoFTg sources.
- Optional UNet++ training and inference, desktop labelling, SunPy/EMD helpers, and WaLSAtools dependencies.
- Wheel and source distributions with explicit package contents and licence metadata.
- Automated upstream update proposals and tag-based Trusted Publishing.

## 1.0.0

Adaptive spectral line fitting and publication examples.
