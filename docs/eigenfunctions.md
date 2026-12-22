# Geometric eigenfunctions

Use ConvexHull to calculate Dirichlet eigenfunctions inside a measured boundary and compare them with those of its convex hull. Dirichlet conditions fix the field to zero at the boundary.

```python
from WaLSAlib import ConvexHull

comparison = ConvexHull.compare_eigenfunctions(
    boundary, resolution=200, n_modes=5,
)
print(comparison.mac)
print(comparison.frequency_shifts_percent)
```

`boundary` is an ordered `(n, 2)` array of `(x, y)` vertices. For a single domain, use `ConvexHull.solve_eigenfunctions(boundary)`.

## Grid and calculation

The solver uses a square-cell grid and a five-point finite-difference approximation to `A = -Laplacian - mass**2 I`. The default is `mass=0`. `resolution` sets the number of grid intervals across the longest side; alternatively, supply an explicit `spacing`.

A comparison uses the same grid for both domains. To compare against a chosen second outline, pass `comparison_boundary`. That outline must enclose the original grid domain. For a fixed grid, construct `EigenfunctionGrid(x, y)` or use `make_eigenfunction_grid`.

Use a simple outer boundary without holes or self-intersections. Increase the resolution and check that the quantities of interest are stable before interpreting small differences. The calculation raises an error for unresolved or disconnected interiors, excessive grid sizes or failed numerical convergence.

## Raster-derived domains

For comparison with numerical results obtained from enlarged binary masks, use the explicit exterior-pixel convention:

```python
import numpy as np

mask = ConvexHull.polygon_mask(2*boundary, tuple(2*np.asarray(image.shape)))
raster_boundary = ConvexHull.raster_outline(mask, upscale=3)
```

The example samples the polygon at twice the input sampling and enlarges the binary mask by a further factor of three. `raster_outline` gives exterior pixel centres in the enlarged grid. To recover the original coordinate units in this example, use `((raster_boundary + 0.5)/3 - 0.5)/2`. Apply the same coordinate transformation to both domains. If independently traced domains do not satisfy the enclosure requirement, solve each with `solve_eigenfunctions` on a shared grid and choose the missing-sample convention for the MAC calculation.

## Results and units

Each domain result contains its boundary, grid, eigenvalues, frequencies and mode fields. `modes` has shape `(ny, nx, n_modes)`, with zero boundary values and NaN outside the domain. Eigenvectors have unit discrete L2 norm. Their signs are arbitrary; modes with nearly equal eigenvalues can also rotate within their shared eigenspace.

Coordinates retain their input units. Eigenvalues therefore have inverse-coordinate units squared, and `sqrt(eigenvalue)/(2*pi)` has inverse-coordinate units. These geometric frequencies need a physical model to be related to observed wave frequencies. A nonzero `mass` shifts the eigenvalues; nonpositive values have undefined real frequencies.

## Compare the domains

The modal assurance criterion (MAC) matrix has original modes in its rows and comparison modes in its columns. Values near one indicate similar spatial patterns. Inspect off-diagonal entries as well as the diagonal because the ordering can change between domains. Mode pairing is a scientific choice, not an automatic relabelling step.

For groups of nearly equal eigenvalues, `eigenspace_agreement` compares the combined spatial subspaces. This is useful when individual eigenvectors rotate within the group.

## Save and explore

```python
comparison.original.save('original_eigenfunctions.npz')
comparison.comparison.save('convex_eigenfunctions.npz')
```

The [worked examples](examples/pore-boundaries.md) show synthetic and observed domains, mode galleries, MAC matrices and geometric frequency shifts. See the [API reference](reference/eigenfunctions.md) for solver controls and result fields.

Methods: Duckenfield et al. (2027, in prep.); [Aldhafeeri et al. (2021)](https://doi.org/10.3847/1538-4357/abec7a); [Aldhafeeri et al. (2022)](https://doi.org/10.3847/1538-4357/ac912b).
