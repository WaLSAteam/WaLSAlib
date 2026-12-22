# How to Cite WaLSAlib

Please cite **WaLSAlib and the methods actually used**. Retain the installed package version and source provenance in your analysis record.

## Main Article and Software Package :octicons-cross-reference-24:

Jafarzadeh, S., Jess, D. B., Stangalini, M., et al. (2026). *Frontiers in Astronomy and Space Sciences*, **13**, 1843842. [doi:10.3389/fspas.2026.1843842](https://doi.org/10.3389/fspas.2026.1843842).

The software archive is available at [doi:10.5281/zenodo.23043078](https://doi.org/10.5281/zenodo.23043078). Cite the exact software release or archived version used alongside the paper.

## Articles for Particular Functions :material-bookshelf:

### SoFT

For analyses using SoFT, also cite **Berretti et al. (2025)**, *Astronomy & Astrophysics*, [doi:10.1051/0004-6361/202452665](https://doi.org/10.1051/0004-6361/202452665). The source is maintained at [mib-unitn/SoFT](https://github.com/mib-unitn/SoFT).

### SoFTg

The SoFTg authors cite **Berretti et al. (2026)**. Consult the [SoFTg repository](https://github.com/mib-unitn/SoFTg) for the corresponding publication details and citation instructions.

## BrightPoints

The main scientific reference is Jafarzadeh et al. (2013), *Structure and dynamics of isolated internetwork Ca II H bright points observed by Sᴜɴʀɪꜱᴇ*, A&A **549**, A116, [doi:10.1051/0004-6361/201220089](https://doi.org/10.1051/0004-6361/201220089). The workflow also draws on Crocker & Grier (1996), *Methods of Digital Video Microscopy for Colloidal Studies*, J. Colloid Interface Sci. **179**, 298–310, [doi:10.1006/jcis.1996.0217](https://doi.org/10.1006/jcis.1996.0217).

Connected-boundary checks, automatic window suggestions and temporal association rules are adaptations. The curvature analysis uses scale-normalised Gaussian derivatives and Hessian eigenvalues; see the [scale-space blob detection documentation](https://scikit-image.org/docs/stable/api/skimage.feature.html#skimage.feature.blob_log) for related concepts.

The [Sᴜɴʀɪꜱᴇ I example](../examples/brightpoints-observation.md) was prepared by **Luke Smith, Queen’s University Belfast (QUB), MSc project**. It is an intensity-based example; association does not establish magnetic connectivity or a unique formation height.

## WaLSAtools

When using the companion analysis package, follow its [citation instructions](https://WaLSA.tools/citation/) as well. Method and software citations serve different reproducibility purposes.

## Source versions

{{ upstream_versions }}

These are the bundled source snapshots read from `vendor/upstream-lock.json`, rather than the upstream repositories' current branch heads.

## Boundary geometry and eigenfunctions

The ConvexHull geometry and MAC routines adapt Timothy J. Duckenfield’s geometry methods with permission; the application is Duckenfield et al. (2027, in prep.). The independent Python Dirichlet solver follows the stated five-point operator and the methods of [Aldhafeeri et al. (2021)](https://doi.org/10.3847/1538-4357/abec7a) and [Aldhafeeri et al. (2022)](https://doi.org/10.3847/1538-4357/ac912b).
