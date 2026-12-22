# Synthetic pore boundaries and eigenfunctions

**Developed by:** WaLSA Team - Shahin Jafarzadeh et al.

Part of [WaLSAlib](https://github.com/WaLSAteam/WaLSAlib). **Notebook code licence:** [Apache License, Version 2.0](https://www.apache.org/licenses/LICENSE-2.0).

**Methods:** Duckenfield et al. (2027, in prep.); Kittler & Illingworth (1986) [doi:10.1016/0031-3203(86)90030-0](https://doi.org/10.1016/0031-3203(86)90030-0); Otsu (1979) [doi:10.1109/TSMC.1979.4310076](https://doi.org/10.1109/TSMC.1979.4310076); Chan & Vese (2001) [doi:10.1109/83.902291](https://doi.org/10.1109/83.902291); Márquez-Neila et al. (2014) [doi:10.1109/TPAMI.2013.106](https://doi.org/10.1109/TPAMI.2013.106); Aldhafeeri et al. (2021), ApJ, 912, 50 [doi:10.3847/1538-4357/abec7a](https://doi.org/10.3847/1538-4357/abec7a); Aldhafeeri et al. (2022), ApJ, 938, 32 [doi:10.3847/1538-4357/ac912b](https://doi.org/10.3847/1538-4357/ac912b).


Measure a pore with two concavities and a neighbouring dark core, then compare the measured domain with its convex hull. The known source mask provides a check on the extracted contour. Figures and the boundary movie are saved in `outputs/`.


## Generate and extract a moderately irregular domain

Gain, offset, small shape changes and noise vary between frames. Boundary identification uses image intensities and explicit feature markers, independently of eigenfunctions and MAC. Flags request inspection; the known synthetic truth provides a separate check.

## Calculate the geometric eigenfunctions

Apply one common coordinate transformation to both geometries. The default mass is zero. The calculation measures how this moderate geometric change affects the spatial eigenfunctions. The frequencies describe the geometric spectrum of each domain.

## Save a boundary movie

The original intensities share a fixed display scale; the segmentation enhancement is not the displayed image. Yellow is the measured contour and cyan dashed its convex hull. GIF export uses Pillow; MP4 requires FFmpeg.

## Interpretation and references

Compare the original and convex mode fields alongside the boundary and added hull area. MAC measures their spatial similarity; geometric frequencies describe the domain spectrum.

Methods: Duckenfield et al. (2027, in prep.); [Aldhafeeri et al. (2021)](https://doi.org/10.3847/1538-4357/abec7a); [Aldhafeeri et al. (2022)](https://doi.org/10.3847/1538-4357/ac912b); [Otsu (1979)](https://doi.org/10.1109/TSMC.1979.4310076); [Chan & Vese (2001)](https://doi.org/10.1109/83.902291); [Márquez-Neila et al. (2014)](https://doi.org/10.1109/TPAMI.2013.106).

