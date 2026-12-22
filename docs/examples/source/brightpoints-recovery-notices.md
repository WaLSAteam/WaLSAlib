# Synthetic bright-point recovery

**Developed by:** WaLSA Team - Shahin Jafarzadeh et al.

Part of [WaLSAlib](https://github.com/WaLSAteam/WaLSAlib). **Notebook code licence:** [Apache License, Version 2.0](https://www.apache.org/licenses/LICENSE-2.0).

**Methods:** Jafarzadeh et al. (2013), A&A, 549, A116 [doi:10.1051/0004-6361/201220089](https://doi.org/10.1051/0004-6361/201220089); Crocker & Grier (1996), J. Colloid Interface Sci., 179, 298–310 [doi:10.1006/jcis.1996.0217](https://doi.org/10.1006/jcis.1996.0217).

A moving compact source crosses a bright structure in eleven observed IMaX line-core images. Run the tracker on the sequence and inspect its measured outline. The known source footprint provides an independent accuracy check.

## Track the source
The same settings are applied to the modified images and the unmodified control. A control detection at the injection site flags possible blending.

## Measured outline
Cyan marks the tracked core. All panels use the same intensity scale. Footprint IoU measures agreement with the known injection, with 1 indicating identical masks.

At frame 37 the measured footprint closely matches the injection. The observed background already contains a brightening at this location, so the contour can include light from both sources. [Sᴜɴʀɪꜱᴇ funding acknowledgement](data/ACKNOWLEDGEMENT.md)
