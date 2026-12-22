# G-band domain eigenfunctions

**Developed by:** WaLSA Team - Shahin Jafarzadeh et al.

Part of [WaLSAlib](https://github.com/WaLSAteam/WaLSAlib). **Notebook code licence:** [Apache License, Version 2.0](https://www.apache.org/licenses/LICENSE-2.0).

**Part of:** Duckenfield et al. (2027, in prep.)

**Methods:** Aldhafeeri et al. (2021), ApJ, 912, 50 [doi:10.3847/1538-4357/abec7a](https://doi.org/10.3847/1538-4357/abec7a); Aldhafeeri et al. (2022), ApJ, 938, 32 [doi:10.3847/1538-4357/ac912b](https://doi.org/10.3847/1538-4357/ac912b).


Calculate eigenfunctions on the frame-864 original and convex domains, then inspect their MAC and geometric frequency shifts. Run the cells in order from this notebook’s directory. Inputs are in `data/Figure2_Gband/`, and figures are saved in `outputs/`.


## Load the image and domains

Trace the supplied original and convex binary masks with `ConvexHull.raster_outline`. The masks are already sampled at twice native resolution. Reproduce the original solver convention by rotating them, enlarging them by three, and using one common normalisation for the exterior pixel centres. The archive supplies the common numerical grid and independent reference fields. The context image uses native pixel coordinates.


## Calculate the eigenfunctions

The operator is `-Laplacian - 0.5**2 I` on a grid with spacing 1/500. The first five modes are ordered by eigenvalue. The following cell checks the calculation against the archived fields and frequencies.


## Eigenfunction gallery

Original modes are the top row; convex-domain modes are the bottom row. Black lines mark the domains. Each field is scaled to its own peak for display, and signs are arbitrary.
The gallery retains the reference solver coordinate frame; the context image uses native image coordinates.


## MAC matrix and geometric frequency shifts

Off-diagonal entries show possible changes in ordering. The low fourth/fifth diagonal entries should be read alongside their off-diagonal correspondences.

## References

Duckenfield et al. (2027, in prep.); [Aldhafeeri et al. (2021)](https://doi.org/10.3847/1538-4357/abec7a); [Aldhafeeri et al. (2022)](https://doi.org/10.3847/1538-4357/ac912b).

