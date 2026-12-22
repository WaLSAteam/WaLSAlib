# G-band eigenfunction inputs

`reference.npz` contains original and convex boundary vertices, common grid axes, archived mode fields, geometric frequencies and frequency shifts for the frame-864 comparison. Native binary masks are provided as `original_mask.png` and `convex_mask.png`.

Load the archive with `numpy.load(path, allow_pickle=False)`. Use the included normalised boundaries and grid together; the displayed image uses native pixel coordinates. File descriptions and checksums are recorded in `provenance.json`.

The notebook `Figure2_Gband_eigenfunctions.ipynb` calculates both domains and plots their eigenfunctions, MAC and geometric frequency shifts.

Methods: Duckenfield et al. (2027, in prep.); [Aldhafeeri et al. (2021)](https://doi.org/10.3847/1538-4357/abec7a); [Aldhafeeri et al. (2022)](https://doi.org/10.3847/1538-4357/ac912b).
