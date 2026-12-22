# Tracking a Sᴜɴʀɪꜱᴇ I bright point in three diagnostics

**Developed by:** WaLSA Team - Shahin Jafarzadeh et al.

Part of [WaLSAlib](https://github.com/WaLSAteam/WaLSAlib). **Notebook code licence:** [Apache License, Version 2.0](https://www.apache.org/licenses/LICENSE-2.0).

**Methods:** Jafarzadeh et al. (2013), A&A, 549, A116 [doi:10.1051/0004-6361/201220089](https://doi.org/10.1051/0004-6361/201220089); Crocker & Grier (1996), J. Colloid Interface Sci., 179, 298–310 [doi:10.1006/jcis.1996.0217](https://doi.org/10.1006/jcis.1996.0217).

Follow one co-registered intensity feature from source frames **32–42 inclusive** on 9 June 2009. The 101 × 101-pixel subfield contains IMaX continuum, IMaX line core and SuFI Ca II H observations. Each contour is measured independently on its own diagnostic. The continuum trajectory and inspected positions at frame 39 constrain which counterpart feature is selected.

Example prepared by **Luke Smith, Queen’s University Belfast (QUB), MSc project**. Cite [Jafarzadeh et al. (2013)](https://doi.org/10.1051/0004-6361/201220089), with methods drawing on [Crocker & Grier (1996)](https://doi.org/10.1006/jcis.1996.0217).


## Identify and track
Gaussian widths are standard deviations in pixels. Set smoothing below the expected core width and the background scale above it. For these line-core images a finer marker image separates nearby peaks while a 27-pixel boxcar follows the extended background. Inspect seed locations on a common registered frame. The area-ratio gate permits either growth or shrinkage.

## Inspect the boundary
The full 101 × 101-pixel subfield is shown in each panel. The top row is the original intensity in greyscale. The lower row shows the positive part of the smoothed intensity minus its broad background in the inferno colour table. Each panel uses the 1st and 99.5th percentiles for display. Display clipping applies only to the plotted image. Cyan marks the measured boundary and the plus marks the original-intensity centre of gravity.

## Target properties
Intensity statistics use original pixels inside the contour. Eccentricity uses the binary footprint in pixel coordinates. Plane-of-image speed uses consecutive residual-weighted tracking centres and the adopted 14.5 km/pixel and nominal 33.27 s cadence. The first speed and speeds across gaps are undefined. Each diagnostic retains its own input intensity units.

The sequence documents an intensity feature. Confirm a magnetic interpretation with independent polarimetry. The observation files, coordinate convention, sampling and funding acknowledgement accompany the [sample](data/ACKNOWLEDGEMENT.md). The restored-image boundary and original-image photometry follow [Jafarzadeh et al. (2013)](https://doi.org/10.1051/0004-6361/201220089).
