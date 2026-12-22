# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0

"""Dirichlet eigenfunctions for planar domains on a square-cell grid.

The operator is -Laplacian - mass**2 I, with zero boundary values. Images use
(y, x), vertices use (x, y), and mode fields use (y, x, mode). Domain
comparisons share one coordinate grid. Eigenvalues have inverse-coordinate
units squared; their associated geometric frequencies need a physical model
for interpretation as solar waves.

Methods: Duckenfield et al. (2027, in prep.); Aldhafeeri et al. (2021),
doi:10.3847/1538-4357/abec7a; Aldhafeeri et al. (2022),
doi:10.3847/1538-4357/ac912b.
"""

from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy import ndimage, sparse
from scipy.sparse.linalg import ArpackNoConvergence, eigsh

from .WaLSA_ConvexHull import (
    BoundaryError, frequency_shifts, get_convex_hull,
    modal_assurance_criterion, polygon_area,
)

__all__ = [
    "EigenfunctionError", "EigenfunctionGrid", "DomainEigenfunctions",
    "DomainComparison", "make_eigenfunction_grid", "solve_eigenfunctions",
    "compare_eigenfunctions", "raster_outline",
]


class EigenfunctionError(ValueError):
    """The requested domain or eigenproblem cannot be resolved as specified."""


def _positive_integer(value, name, minimum=1):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}.")
    return int(value)


def _boundary(values):
    if np.iscomplexobj(values):
        raise ValueError("Boundary coordinates must be real.")
    points = np.asarray(values, dtype=float)
    # polygon_area validates finite, nondegenerate polygon geometry. Retain
    # the caller's coordinate frame and trace sampling without simplification.
    polygon_area(points)
    if np.array_equal(points[0], points[-1]):
        points = points[:-1]
    keep = np.r_[True, np.any(np.diff(points, axis=0) != 0, axis=1)]
    return points[keep].copy()


def raster_outline(mask: ArrayLike, *, upscale: int = 1) -> NDArray:
    """Trace the exterior pixel centres of a binary feature mask.

    True pixels identify the feature. The mask must contain one connected
    feature surrounded by background. For an integer upscale > 1, use
    pixel-centred cubic convolution (Keys kernel, a=-0.5), symmetric edge
    extension and a half-intensity threshold. Returned (x, y) coordinates
    are zero-based pixel centres on the enlarged grid. Exterior background
    centres are four-neighbours of the feature, ordered along its outer
    boundary. Interior holes are excluded from this outer trace.

    This raster convention supports comparisons with domain eigenfunctions
    derived from enlarged binary images. It changes the domain by a sampling
    dependent amount; use measured polygons directly for new polygon-based
    calculations unless a raster-domain convention is required.
    """
    from skimage.measure import find_contours

    factor = _positive_integer(upscale, "upscale")
    image = np.asarray(mask)
    if image.ndim != 2 or min(image.shape) < 3 or not np.isin(image, [0, 1]).all():
        raise ValueError("Supply a two-dimensional binary mask.")
    if image.size*factor**2 > 25_000_000:
        raise ValueError("Enlarged raster exceeds the allocation limit.")
    image = image.astype(bool)
    if ndimage.label(image)[1] != 1 or np.any(image[[0, -1]]) or np.any(image[:, [0, -1]]):
        raise EigenfunctionError("The mask must contain one connected feature surrounded by background.")
    if factor > 1:
        image = image.astype(float)
        for axis, length in enumerate(image.shape):
            sample = (np.arange(length*factor)+.5)/factor-.5
            indices = np.floor(sample).astype(int)[:, None]+np.arange(-1, 3)
            distance = np.abs(sample[:, None]-indices)
            weights = np.where(distance <= 1, 1.5*distance**3-2.5*distance**2+1,
                               np.where(distance < 2, -.5*distance**3+2.5*distance**2-4*distance+2, 0))
            indices %= 2*length
            indices = np.where(indices < length, indices, 2*length-indices-1)
            values = np.moveaxis(image, axis, 0)
            image = np.moveaxis(np.einsum("ij,ij...->i...", weights, values[indices], optimize=False), 0, axis)
        image = image > .5
    if ndimage.label(image)[1] != 1 or np.any(image[[0, -1]]) or np.any(image[:, [0, -1]]):
        raise EigenfunctionError("The enlarged feature is disconnected or touches the image edge.")

    # Marching squares locates half-pixel interfaces. For each crossing,
    # select the adjacent background centre and merge consecutive duplicates.
    # This preserves the order of the eight-connected exterior trace.
    image = ndimage.binary_fill_holes(image)
    contour = max(find_contours(image, .5, fully_connected="low"), key=len)
    low = np.floor(contour).astype(int)
    high = np.ceil(contour).astype(int)
    points = np.where(image[low[:, 0], low[:, 1]][:, None], high, low)[:, ::-1]
    points = points[:-1]
    points = points[np.any(points != np.roll(points, 1, axis=0), axis=1)]
    return _boundary(points)


@dataclass(frozen=True)
class EigenfunctionGrid:
    """Uniform square Cartesian grid, with finite increasing coordinate axes.

    x and y are one-dimensional vectors in the same units as the polygon.
    Both axes must have the same spacing. Arrays are copied and made read-only
    so a computed result cannot be silently reinterpreted on altered axes.
    """

    x: NDArray
    y: NDArray

    def __post_init__(self):
        axes = [np.asarray(a, dtype=float).copy() for a in (self.x, self.y)]
        for axis in axes:
            if axis.ndim != 1 or len(axis) < 3 or not np.isfinite(axis).all():
                raise ValueError("Grid axes must be finite vectors of length >= 3.")
            step = np.diff(axis)
            if np.any(step <= 0) or not np.allclose(step, step[0], rtol=1e-10, atol=1e-14*abs(step[0])):
                raise ValueError("Grid axes must be increasing and uniformly spaced.")
        if not np.isclose(axes[0][1]-axes[0][0], axes[1][1]-axes[1][0], rtol=1e-10, atol=0):
            raise ValueError("Both grid axes must have equal spacing.")
        for name, axis in zip(("x", "y"), axes):
            axis.flags.writeable = False
            object.__setattr__(self, name, axis)

    @property
    def spacing(self) -> float:
        return float(self.x[1]-self.x[0])

    @property
    def shape(self) -> tuple[int, int]:
        return len(self.y), len(self.x)


@dataclass
class DomainEigenfunctions:
    """Increasing geometric eigenvalues and their real spatial eigenfunctions.

    modes has shape (ny, nx, n_modes): NaN outside the inclusive polygon,
    zero on grid points exactly on its boundary, and eigenvector values at
    strict interior points. Each interior eigenvector has unit discrete L2
    norm; this is not unit wave-energy normalisation. Its largest-magnitude
    value is positive to fix the otherwise arbitrary sign. Near-degenerate
    eigenvectors can still rotate within their common eigenspace.

    relative_residuals refer to the assembled shifted operator. The mask and
    rasterisation are part of the discretisation, not a subpixel boundary
    correction. Grid refinement is needed to assess spatial convergence.
    """

    boundary: NDArray
    grid: EigenfunctionGrid
    domain_mask: NDArray
    interior_mask: NDArray
    eigenvalues: NDArray
    modes: NDArray
    relative_residuals: NDArray
    mass: float

    @property
    def frequencies(self) -> NDArray:
        """sqrt(lambda)/(2*pi), in inverse coordinate units; NaN for lambda<=0.

        A large mass shift can produce nonpositive eigenvalues. Those remain
        valid algebraic eigenvalues, but have no positive real frequency in
        this convention. They are never clipped or silently made positive.
        """
        frequencies = np.full(self.eigenvalues.shape, np.nan)
        positive = self.eigenvalues > 0
        frequencies[positive] = np.sqrt(self.eigenvalues[positive])/(2*np.pi)
        return frequencies

    def save(self, filename: str | Path):
        """Write grid, polygon, fields and diagnostics to NPZ without pickle."""
        np.savez_compressed(
            filename, schema_version=np.array(1), boundary=self.boundary,
            x=self.grid.x, y=self.grid.y, domain_mask=self.domain_mask,
            interior_mask=self.interior_mask, eigenvalues=self.eigenvalues,
            modes=self.modes, relative_residuals=self.relative_residuals,
            settings_json=np.array(json.dumps({"mass": self.mass, "operator": "-Laplacian-mass^2", "boundary_condition": "Dirichlet", "normalisation": "discrete_L2"})),
        )


@dataclass
class DomainComparison:
    """Two domain solutions on one grid, individual MAC and frequency shifts.

    MAC rows index original modes and columns index comparison modes. The
    comparison mask is the inclusive original polygon. Frequencies are paired
    by increasing eigenvalue rank, without matching or reordering. The second
    domain defaults to the exact convex hull; an explicit comparison_boundary
    can instead replay an independently rasterised reference geometry.
    """

    original: DomainEigenfunctions
    comparison: DomainEigenfunctions
    mac: NDArray
    frequency_shifts_percent: NDArray


def make_eigenfunction_grid(*boundaries: ArrayLike, spacing: float | None = None,
                           resolution: int = 200, padding: int = 2,
                           bounds: tuple[float, float, float, float] | None = None,
                           max_grid_points: int = 4_000_000) -> EigenfunctionGrid:
    """Construct a common square-cell grid for the supplied polygons.

    With spacing=None, resolution sets the intervals across the longest combined
    side. Coordinates retain their units. Padding adds cells around the domain;
    explicit bounds=(xmin,xmax,ymin,ymax) instead fix the origin and extent.
    Grid axes stop at the last point within the chosen bounds. Record the axes
    when comparing calculations: shifting the grid can change the rasterised
    boundary. max_grid_points limits the allocation.
    """
    if not boundaries:
        raise ValueError("Supply at least one polygon.")
    polygons = [_boundary(p) for p in boundaries]
    resolution = _positive_integer(resolution, "resolution", 3)
    padding = _positive_integer(padding, "padding", 0)
    limit = _positive_integer(max_grid_points, "max_grid_points", 9)
    joined = np.concatenate(polygons)
    lo, hi = joined.min(axis=0), joined.max(axis=0)
    if spacing is None:
        spacing = float(np.max(hi-lo)/resolution)
    if not np.isfinite(spacing) or spacing <= 0:
        raise ValueError("spacing must be finite and positive.")
    if bounds is None:
        lo, hi = lo-padding*spacing, hi+padding*spacing
    else:
        if len(bounds) != 4 or not np.isfinite(bounds).all():
            raise ValueError("bounds must be finite (xmin,xmax,ymin,ymax).")
        lo, hi = np.array([bounds[0], bounds[2]]), np.array([bounds[1], bounds[3]])
        if np.any(hi <= lo):
            raise ValueError("Grid upper bounds must exceed lower bounds.")
    intervals = (hi-lo)/spacing
    if not np.isfinite(intervals).all() or np.any(intervals > limit):
        raise ValueError("Grid exceeds max_grid_points; inspect spacing and coordinate units.")
    counts = np.floor(intervals+1e-12).astype(np.int64)+1
    if np.any(counts < 3) or int(counts[0])*int(counts[1]) > limit:
        raise ValueError("Grid is too small or exceeds max_grid_points; inspect spacing and coordinate units.")
    return EigenfunctionGrid(lo[0]+np.arange(counts[0])*spacing,
                             lo[1]+np.arange(counts[1])*spacing)


def _domain_masks(boundary, grid):
    """Inclusive and strict-interior polygon masks with explicit edge tests."""
    origin, h = np.array([grid.x[0], grid.y[0]]), grid.spacing
    vertices = (boundary-origin)/h
    size = np.array([len(grid.x), len(grid.y)])
    tolerance = 64*np.finfo(float).eps*max(1., float(np.max(np.abs(vertices))))
    if np.any(vertices.min(axis=0) < -tolerance) or np.any(vertices.max(axis=0) > size-1+tolerance):
        raise EigenfunctionError("The grid does not contain the polygon; enlarge its bounds.")
    low = np.maximum(0, np.ceil(vertices.min(axis=0)-tolerance).astype(int))
    high = np.minimum(size-1, np.floor(vertices.max(axis=0)+tolerance).astype(int))
    x, y = np.arange(low[0], high[0]+1)[None, :], np.arange(low[1], high[1]+1)[:, None]
    inside = np.zeros((y.size, x.size), bool)
    on_edge = np.zeros_like(inside)
    for start, end in zip(vertices, np.roll(vertices, -1, axis=0)):
        dx, dy = end-start
        if dy != 0:
            inside ^= ((start[1] > y) != (end[1] > y)) & (x < start[0]+(y-start[1])*dx/dy)
        cross = (x-start[0])*dy-(y-start[1])*dx
        on_edge |= ((np.abs(cross) <= tolerance*np.hypot(dx, dy)) &
                    (x >= min(start[0], end[0])-tolerance) & (x <= max(start[0], end[0])+tolerance) &
                    (y >= min(start[1], end[1])-tolerance) & (y <= max(start[1], end[1])+tolerance))
    inclusive, interior = np.zeros(grid.shape, bool), np.zeros(grid.shape, bool)
    region = np.s_[low[1]:high[1]+1, low[0]:high[0]+1]
    inclusive[region], interior[region] = inside | on_edge, inside & ~on_edge
    return inclusive, interior


def _dirichlet_matrix(interior, spacing):
    """Positive five-point -Laplacian, with zero exterior/boundary values."""
    count = int(interior.sum())
    numbering = np.full(interior.shape, -1, dtype=np.int64)
    numbering[interior] = np.arange(count)
    rows, columns, data = [np.arange(count)], [np.arange(count)], [np.full(count, 4.)]
    # Each edge is inserted in both directions. Array storage order only
    # uses a consistent mapping from grid cells to matrix rows.
    for first, second in ((numbering[:, :-1], numbering[:, 1:]), (numbering[:-1], numbering[1:])):
        support = (first >= 0) & (second >= 0)
        a, b = first[support], second[support]
        rows.extend((a, b)); columns.extend((b, a))
        data.extend((-np.ones(len(a)), -np.ones(len(a))))
    return sparse.coo_matrix((np.concatenate(data)/spacing**2,
                              (np.concatenate(rows), np.concatenate(columns))), shape=(count, count)).tocsc()


def solve_eigenfunctions(boundary: ArrayLike, *, grid: EigenfunctionGrid | None = None,
                         n_modes: int = 5, spacing: float | None = None,
                         resolution: int = 200, mass: float = 0.,
                         tolerance: float = 1e-10, residual_tolerance: float = 1e-7,
                         max_iterations: int | None = None,
                         max_interior_points: int = 500_000) -> DomainEigenfunctions:
    """Solve the lowest Dirichlet eigenfunctions on a five-point grid.

    Boundary coordinates retain their input units. Supply grid for a fixed or
    shared grid, or choose spacing/resolution. mass has inverse-coordinate units
    and defaults to zero. Eigenvalues are ordered algebraically; nonpositive
    values have undefined real frequencies. The calculation uses a deterministic
    starting vector and sign convention.

    Invalid or unresolved domains, excessive allocations, failed convergence
    and excessive residuals raise. Call result.save to write an archive.
    """
    polygon = _boundary(boundary)
    n_modes = _positive_integer(n_modes, "n_modes")
    max_interior_points = _positive_integer(max_interior_points, "max_interior_points", 3)
    if not np.isfinite(mass) or mass < 0:
        raise ValueError("mass must be finite and nonnegative.")
    if not np.isfinite(tolerance) or tolerance <= 0 or not np.isfinite(residual_tolerance) or residual_tolerance <= 0:
        raise ValueError("Eigensolver and residual tolerances must be finite and positive.")
    if max_iterations is not None:
        max_iterations = _positive_integer(max_iterations, "max_iterations")
    if grid is not None and spacing is not None:
        raise ValueError("Supply an explicit grid or spacing, not both.")
    if grid is None:
        grid = make_eigenfunction_grid(polygon, spacing=spacing, resolution=resolution)
    if not isinstance(grid, EigenfunctionGrid):
        raise TypeError("grid must be an EigenfunctionGrid.")
    if len(grid.x)*len(grid.y)*n_modes > 50_000_000:
        raise ValueError("Requested mode fields exceed the allocation limit; reduce grid size or mode count.")
    inclusive, interior = _domain_masks(polygon, grid)
    count = int(interior.sum())
    if count <= n_modes or count > max_interior_points:
        raise EigenfunctionError("The interior needs more points than modes and must not exceed max_interior_points.")
    if np.any(interior[[0, -1]]) or np.any(interior[:, [0, -1]]):
        raise EigenfunctionError("Strict interior touches the grid edge; enlarge the grid.")
    if ndimage.label(interior)[1] != 1:
        raise EigenfunctionError("Strict interior is disconnected at this grid spacing; inspect the domain or refine the grid.")
    laplacian = _dirichlet_matrix(interior, grid.spacing)
    try:
        # A non-constant start excites antisymmetric as well as fundamental
        # modes. A fixed generator avoids changes to the caller's random state.
        initial = np.random.default_rng(0).normal(size=count)
        values, vectors = eigsh(laplacian, k=n_modes, sigma=0., which="LM", v0=initial,
                               tol=tolerance, maxiter=max_iterations)
    except ArpackNoConvergence as exc:
        raise EigenfunctionError("Eigenfunctions did not converge; refine solver settings explicitly.") from exc
    order = np.argsort(values)
    values, vectors = values[order]-mass**2, vectors[:, order]
    largest = np.argmax(np.abs(vectors), axis=0)
    signs = np.sign(vectors[largest, np.arange(n_modes)])
    vectors *= signs
    shifted = laplacian @ vectors-mass**2*vectors
    # Relative-to-eigenvalue residuals are ill-defined at a zero shifted
    # eigenvalue. Use the stencil's operator scale for that narrow case.
    operator_scale = 8/grid.spacing**2+mass**2
    denominator = np.where(np.abs(values) > np.sqrt(np.finfo(float).eps)*operator_scale,
                           np.abs(values), operator_scale)
    residuals = np.linalg.norm(shifted-vectors*values, axis=0)/(denominator*np.linalg.norm(vectors, axis=0))
    if not np.isfinite(values).all() or not np.isfinite(residuals).all() or np.max(residuals) > residual_tolerance:
        raise EigenfunctionError("Eigenpair residual exceeds residual_tolerance.")
    fields = np.full((*grid.shape, n_modes), np.nan)
    fields[inclusive] = 0.
    fields[interior] = vectors
    return DomainEigenfunctions(polygon, grid, inclusive, interior, values, fields, residuals, float(mass))


def compare_eigenfunctions(boundary: ArrayLike, comparison_boundary: ArrayLike | None = None, *,
                           grid: EigenfunctionGrid | None = None, n_modes: int = 5,
                           spacing: float | None = None, resolution: int = 200,
                           mass: float = 0., **solver_options) -> DomainComparison:
    """Solve an original domain and its hull, then calculate common-grid MAC.

    The default comparison is the exact convex hull. Supplying another polygon
    permits explicit replay of rasterised reference boundaries. Its inclusive
    mask must enclose the original comparison domain. Both domains share axes,
    spacing and mass; neither is individually normalised or recentered.
    Nonpositive eigenvalues prevent real-valued frequency-shift calculation
    and raise here; use solve_eigenfunctions to inspect those algebraic cases.
    """
    original_boundary = _boundary(boundary)
    comparison_boundary = get_convex_hull(original_boundary) if comparison_boundary is None else _boundary(comparison_boundary)
    if grid is not None and spacing is not None:
        raise ValueError("Supply an explicit grid or spacing, not both.")
    if grid is None:
        grid = make_eigenfunction_grid(original_boundary, comparison_boundary, spacing=spacing, resolution=resolution)
    original = solve_eigenfunctions(original_boundary, grid=grid, n_modes=n_modes, mass=mass, **solver_options)
    comparison = solve_eigenfunctions(comparison_boundary, grid=grid, n_modes=n_modes, mass=mass, **solver_options)
    if np.any(original.domain_mask & ~comparison.domain_mask):
        raise EigenfunctionError("The comparison polygon does not enclose the original grid domain.")
    mac = modal_assurance_criterion(original.modes, comparison.modes, original.domain_mask,
                                   grid_u=(grid.y, grid.x), grid_v=(grid.y, grid.x))
    if not np.isfinite(original.frequencies).all() or not np.isfinite(comparison.frequencies).all():
        raise EigenfunctionError("Frequency shifts require positive eigenvalues; reduce mass or inspect individual solutions.")
    shifts = frequency_shifts(original.frequencies, comparison.frequencies)
    return DomainComparison(original, comparison, mac, shifts)
