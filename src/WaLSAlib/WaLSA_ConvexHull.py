# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods: Otsu (1979); doi:10.1109/TSMC.1979.4310076.

"""Intensity boundaries, convex geometry and modal comparisons.

Images use (y, x), cubes default to (time, y, x), and vertices use (x, y)
pixel-centre coordinates. Polygons describe one outer boundary without a
repeated closing vertex. Exact hull vertices, sampled outlines and pixel
masks are distinct measurements.

Methods: Duckenfield et al. (2027, in prep.); Kittler & Illingworth (1986),
doi:10.1016/0031-3203(86)90030-0.
"""

from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path
from typing import Any

import contourpy
import numpy as np
import scipy
from numpy.typing import ArrayLike, NDArray
from scipy.spatial import ConvexHull, QhullError

__all__ = [
    "WaLSA_ConvexHull", "ThresholdResult", "BoundaryResult", "HullFrame",
    "ConvexHullResult", "BoundaryError", "ThresholdError", "threshold_intensity",
    "minimum_error_threshold", "otsu_threshold", "binsize_fd", "extract_boundary",
    "get_convex_hull", "polygon_area", "polygon_centroid", "polygon_mask",
    "curvelength", "densify_boundary", "resample_boundary", "convex_boundary_radial",
    "get_bdry_parameters", "modal_assurance_criterion", "frequency_shifts",
    "boundaries_from_idl", "boundaries_to_idl", "eigenspace_agreement",
    "ellipse_eccentricity",
]


class ThresholdError(ValueError):
    """The data do not support a finite two-class threshold."""


class BoundaryError(ValueError):
    """A closed, nondegenerate feature boundary could not be obtained."""


@dataclass
class ThresholdResult:
    """Threshold and auditable histogram; criterion describes splits after bins.

    For MET, criterion is J(T) (minimise); for Otsu, between-class variance
    (maximise). Invalid splits are NaN. The last histogram bin has no split.
    """

    threshold: float
    method: str
    counts: NDArray
    edges: NDArray
    centres: NDArray
    criterion: NDArray
    selected_indices: NDArray
    histogram: str
    location: str


@dataclass
class BoundaryResult:
    """A selected outer contour in pixels and its pixel-centre interior mask.

    centroid is (x, y); centroid_method records intensity, geometric (polygon
    area), or binary (pixel-centre mean) weighting. diagnostics records any
    filled intensity islands and excluded open contours. threshold_result is
    None when a scalar intensity threshold was supplied.
    """

    boundary: NDArray
    mask: NDArray
    centroid: NDArray
    threshold: float
    centroid_method: str
    threshold_result: ThresholdResult | None
    candidate_count: int
    diagnostics: tuple[str, ...]


@dataclass
class HullFrame:
    """Measured boundary, exact hull, sampled hull and shape measurements.

    Vertices remain in pixels. Metrics use the requested (sx, sy) spacing;
    pixel_count counts mask pixels. hull_mask uses the exact hull. The
    metrics_geometry field records the geometry used for the metrics.
    """

    original: BoundaryResult
    hull: NDArray
    sampled_boundary: NDArray
    hull_mask: NDArray
    metrics: dict[str, float]
    metrics_geometry: str


@dataclass
class ConvexHullResult:
    """Frame-preserving results, including failures when errors='record'.

    frames[i] is None on failure, with messages[i] explaining why. samples and
    thresholds have NaNs for failed frames. No failed time step is dropped.
    """

    frames: tuple[HullFrame | None, ...]
    messages: tuple[str | None, ...]
    image_shape: tuple[int, int]
    settings: dict[str, Any]

    @property
    def valid(self) -> NDArray:
        return np.array([f is not None for f in self.frames], dtype=bool)

    @property
    def thresholds(self) -> NDArray:
        return np.array([np.nan if f is None else f.original.threshold for f in self.frames])

    @property
    def centroids(self) -> NDArray:
        return np.array([np.full(2, np.nan) if f is None else f.original.centroid
                         for f in self.frames])

    @property
    def samples(self) -> NDArray:
        return np.stack([np.full((self.settings["n_samples"], 2), np.nan)
                         if f is None else f.sampled_boundary for f in self.frames])

    def save(self, filename: str | Path) -> None:
        """Save an NPZ archive loadable with np.load(..., allow_pickle=False).

        Includes padded original/hull coordinates and counts, masks, centroids,
        samples, thresholds, metrics, diagnostics and JSON settings. Failed
        masks are False; consult valid before interpreting them. Histogram
        criterion arrays remain available on the in-memory frame results.
        """
        boundaries = [None if f is None else f.original.boundary for f in self.frames]
        hulls = [None if f is None else f.hull for f in self.frames]
        keys = tuple(next((f.metrics for f in self.frames if f is not None), {}))
        np.savez_compressed(
            filename, schema_version=np.array(1), valid=self.valid,
            messages=np.array([m or "" for m in self.messages]),
            settings_json=np.array(json.dumps(self.settings, sort_keys=True)),
            boundaries_idl=boundaries_to_idl(boundaries),
            boundary_counts=np.array([0 if p is None else len(p) for p in boundaries]),
            hulls_idl=boundaries_to_idl(hulls),
            hull_counts=np.array([0 if p is None else len(p) for p in hulls]),
            samples=self.samples, centroids=self.centroids, thresholds=self.thresholds,
            masks=np.stack([np.zeros(self.image_shape, bool) if f is None else
                            f.original.mask for f in self.frames]),
            hull_masks=np.stack([np.zeros(self.image_shape, bool) if f is None else
                                 f.hull_mask for f in self.frames]),
            metric_keys=np.array(keys, dtype=str),
            metrics=np.array([[np.nan] * len(keys) if f is None else
                              [f.metrics[k] for k in keys] for f in self.frames]),
            diagnostics=np.array(["" if f is None else "; ".join(f.original.diagnostics)
                                  for f in self.frames]),
        )


def _integer(value: Any, name: str, minimum: int = 1) -> int:
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
        raise ValueError(f"{name} must be an integer >= {minimum}.")
    if value < minimum:
        raise ValueError(f"{name} must be >= {minimum}.")
    return int(value)


def _finite_values(data: ArrayLike, mask: ArrayLike | None = None) -> NDArray:
    a = np.asarray(data, dtype=float)
    keep = np.isfinite(a)
    if mask is not None:
        m = np.asarray(mask, dtype=bool)
        if m.shape != a.shape:
            raise ValueError("Histogram mask must have the same shape as the data.")
        keep &= m
    values = a[keep]
    if values.size < 2 or np.ptp(values) == 0:
        raise ThresholdError("At least two distinct finite intensities are required.")
    return values


def binsize_fd(data: ArrayLike) -> float:
    """Freedman–Diaconis width, 2 IQR / n**(1/3), with linear quantiles.

    Finite values only; zero IQR raises instead of silently choosing another
    histogram. Supply explicit bins or bin_width for quantised/spiked data.
    """
    values = _finite_values(data)
    q25, q75 = np.quantile(values, [0.25, 0.75], method="linear")
    width = float(2 * (q75 - q25) / np.cbrt(values.size))
    if width <= 0:
        raise ThresholdError("Freedman–Diaconis width is zero; supply bins or bin_width.")
    return width


def threshold_intensity(
    data: ArrayLike, *, method: str = "met", bins: int | str | ArrayLike = "fd",
    bin_width: float | None = None, histogram: str = "idl", location: str = "centre",
    mask: ArrayLike | None = None, min_class_probability: float = 0.0,
) -> ThresholdResult:
    """Calculate a minimum-error or Otsu threshold and its histogram diagnostics.

    The default histogram uses the Freedman--Diaconis width, starting at the
    lowest finite intensity. Explicit bin_width uses the same fixed-width rule;
    histogram='numpy', integer bins and supplied edges use NumPy binning.
    Explicit edges must enclose the selected finite data.

    location='centre' selects the lower-class bin centre; 'edge' selects the
    split edge. Minimum-error thresholding needs two nonzero-variance classes
    and takes the first minimum. Otsu averages tied maxima. Nonfinite samples
    are omitted from the histogram.
    """
    if method not in {"met", "otsu"}:
        raise ValueError("method must be 'met' or 'otsu'.")
    if histogram not in {"idl", "numpy"} or location not in {"centre", "edge"}:
        raise ValueError("Use histogram='idl'/'numpy', location='centre'/'edge'.")
    if not np.isfinite(min_class_probability) or not 0 <= min_class_probability < 0.5:
        raise ValueError("min_class_probability must lie in [0, 0.5).")
    values = _finite_values(data, mask)
    fixed = bin_width is not None or (histogram == "idl" and isinstance(bins, str) and bins == "fd")
    if bin_width is not None and not (isinstance(bins, str) and bins == "fd"):
        raise ValueError("Specify bins or bin_width, not both.")
    if fixed:
        width = binsize_fd(values) if bin_width is None else float(bin_width)
        if not np.isfinite(width) or width <= 0:
            raise ValueError("bin_width must be finite and positive.")
        n = int(np.floor(np.ptp(values) / width)) + 1
        if n > 1_000_000:
            raise ValueError("Histogram exceeds one million bins; increase bin_width.")
        edges = values.min() + np.arange(n + 1, dtype=float) * width
        if np.any(np.diff(edges) <= 0):
            raise ValueError("Bin width is below floating-point resolution.")
    else:
        if isinstance(bins, (int, np.integer)):
            _integer(bins, "bins", 2)
            if bins > 1_000_000:
                raise ValueError("Histogram exceeds one million bins.")
        edges = np.histogram_bin_edges(values, bins=bins)
        if edges.ndim != 1 or len(edges) < 3 or not np.all(np.isfinite(edges)) or np.any(np.diff(edges) <= 0):
            raise ValueError("Histogram edges must be finite and strictly increasing.")
        if edges[0] > values.min() or edges[-1] < values.max():
            raise ValueError("Histogram edges must enclose every selected finite value.")
    counts, edges = np.histogram(values, bins=edges)
    if len(counts) < 2:
        raise ThresholdError("Histogram has fewer than two bins; use a smaller bin_width.")
    centres = edges[:-1] + np.diff(edges) / 2
    # Shift before cumulative moments; reverse accumulation avoids subtracting
    # two nearly equal totals in the small upper class.
    x = np.asarray(centres - centres[0], dtype=np.longdouble)
    p = counts.astype(np.longdouble) / counts.sum()

    def moments(prob: NDArray, coords: NDArray) -> tuple[NDArray, NDArray, NDArray]:
        w = np.cumsum(prob)
        with np.errstate(divide="ignore", invalid="ignore"):
            mu = np.cumsum(prob * coords) / w
            var = np.cumsum(prob * coords * coords) / w - mu * mu
        return w, mu, np.maximum(var, 0)

    w1, mu1, var1 = (v[:-1] for v in moments(p, x))
    w2, mu2, var2 = (v[::-1][1:] for v in moments(p[::-1], x[::-1]))
    good = (w1 > min_class_probability) & (w2 > min_class_probability)
    criterion = np.full(len(counts) - 1, np.nan, dtype=np.longdouble)
    if method == "met":
        # A one-bin class has zero variance, even if roundoff suggests otherwise.
        support1 = np.cumsum(counts > 0)[:-1]
        support2 = np.cumsum((counts > 0)[::-1])[::-1][1:]
        good &= (var1 > 0) & (var2 > 0) & (support1 >= 2) & (support2 >= 2)
        criterion[good] = (1 + w1[good] * np.log(var1[good]) + w2[good] * np.log(var2[good])
                           - 2 * (w1[good] * np.log(w1[good]) + w2[good] * np.log(w2[good])))
        if not np.any(np.isfinite(criterion)):
            raise ThresholdError("MET requires two populated, nonzero-variance classes; change bins or explicitly use Otsu.")
        selected = np.array([np.nanargmin(criterion)])
    else:
        criterion[good] = w1[good] * w2[good] * (mu1[good] - mu2[good]) ** 2
        if not np.any(np.isfinite(criterion)):
            raise ThresholdError("Otsu requires two populated histogram classes.")
        selected = np.flatnonzero(criterion == np.nanmax(criterion))
    locations = centres[:-1] if location == "centre" else edges[1:-1]
    return ThresholdResult(float(np.mean(locations[selected])), method, counts, edges,
                           centres, np.asarray(criterion, float), selected,
                           "fixed_width" if fixed else "numpy", location)


def minimum_error_threshold(data: ArrayLike, **kwargs: Any) -> float:
    """Scalar MET convenience function; see threshold_intensity for options."""
    return threshold_intensity(data, method="met", **kwargs).threshold


def otsu_threshold(data: ArrayLike, **kwargs: Any) -> float:
    """Scalar Otsu convenience function; see threshold_intensity for options."""
    return threshold_intensity(data, method="otsu", **kwargs).threshold


def _points(points: ArrayLike, *, minimum: int = 3) -> NDArray:
    p = np.asarray(points, dtype=float)
    if p.ndim != 2 or p.shape[1] != 2 or not np.all(np.isfinite(p)):
        raise BoundaryError("Points must be a finite (n, 2) array of (x, y) coordinates.")
    if len(p) > 1:
        p = p[np.r_[True, np.any(np.diff(p, axis=0) != 0, axis=1)]]
        if len(p) > 1 and np.array_equal(p[0], p[-1]):
            p = p[:-1]
    if len(p) < minimum:
        raise BoundaryError(f"At least {minimum} distinct consecutive points are required.")
    return p.copy()


def _signed_area(p: NDArray) -> float:
    q = p - p[0]  # translation improves precision for world coordinates
    return float(np.sum(q[:, 0] * np.roll(q[:, 1], -1) - q[:, 1] * np.roll(q[:, 0], -1)) / 2)


def _polygon(points: ArrayLike, *, canonical: bool = False) -> NDArray:
    p = _points(points)
    area = _signed_area(p)
    if abs(area) <= np.finfo(float).eps * float(np.max(np.ptp(p, axis=0))) ** 2:
        raise BoundaryError("Polygon has zero or numerically negligible area.")
    if area < 0:
        p = p[::-1]
    if canonical:
        p = np.roll(p, -np.lexsort((p[:, 1], p[:, 0]))[0], axis=0)
    return p


def polygon_area(points: ArrayLike) -> float:
    """Shoelace area of an ordered simple polygon, closing its final edge."""
    return abs(_signed_area(_polygon(points)))


def polygon_centroid(points: ArrayLike) -> NDArray:
    """Area centroid of an ordered simple polygon (not its vertex average)."""
    p = _polygon(points)
    q = p - p[0]
    nxt = np.roll(q, -1, axis=0)
    cross = q[:, 0] * nxt[:, 1] - nxt[:, 0] * q[:, 1]
    return np.sum((q + nxt) * cross[:, None], axis=0) / (3 * cross.sum()) + p[0]


def curvelength(points: ArrayLike, *, closed: bool = True) -> float:
    """Sum Euclidean segment lengths, including the closing edge by default.

    An explicitly repeated endpoint closes the path even with closed=False.
    """
    raw = np.asarray(points, dtype=float)
    p = _points(raw, minimum=2)
    length = np.linalg.norm(np.diff(p, axis=0), axis=1).sum()
    if closed or np.array_equal(raw[0], raw[-1]):
        length += np.linalg.norm(p[0] - p[-1])
    return float(length)


def polygon_mask(points: ArrayLike, shape: tuple[int, int]) -> NDArray:
    """Rasterise a simple polygon at integer pixel centres, including its edges.

    shape is (ny, nx). Subpixel geometry is not rounded or shifted. The mask is
    clipped to the image, while the input polygon itself is unchanged.
    """
    p = _polygon(points)
    if len(shape) != 2:
        raise ValueError("shape must be (ny, nx).")
    ny, nx = (_integer(v, "shape dimension") for v in shape)
    result = np.zeros((ny, nx), dtype=bool)
    lo = np.maximum(np.ceil(p.min(axis=0)), [0, 0]).astype(int)
    hi = np.minimum(np.floor(p.max(axis=0)), [nx - 1, ny - 1]).astype(int)
    if np.any(hi < lo):
        return result
    x = np.arange(lo[0], hi[0] + 1)[None, :]
    y = np.arange(lo[1], hi[1] + 1)[:, None]
    inside = np.zeros((y.size, x.size), bool)
    on_edge = np.zeros_like(inside)
    tol = 32 * np.finfo(float).eps * max(1.0, float(np.max(np.abs(p))))
    for a, b in zip(p, np.roll(p, -1, axis=0)):
        dx, dy = b - a
        if dy != 0:
            inside ^= ((a[1] > y) != (b[1] > y)) & (x < a[0] + (y - a[1]) * dx / dy)
        cross = (x - a[0]) * dy - (y - a[1]) * dx
        on_edge |= ((np.abs(cross) <= tol * np.hypot(dx, dy)) &
                    (x >= min(a[0], b[0]) - tol) & (x <= max(a[0], b[0]) + tol) &
                    (y >= min(a[1], b[1]) - tol) & (y <= max(a[1], b[1]) + tol))
    result[lo[1]:hi[1] + 1, lo[0]:hi[0] + 1] = inside | on_edge
    return result


def _image(image: ArrayLike) -> NDArray:
    a = np.asarray(image, dtype=float)
    if a.ndim != 2 or min(a.shape) < 2:
        raise ValueError("image must be a (ny, nx) array, at least 2 by 2.")
    return a


def extract_boundary(
    image: ArrayLike, *, threshold: float | None = None, method: str = "met",
    bins: int | str | ArrayLike = "fd", bin_width: float | None = None,
    histogram: str = "idl", threshold_location: str = "centre",
    foreground: str = "dark", selection: str = "largest", seed: ArrayLike | None = None,
    previous_mask: ArrayLike | None = None, roi: ArrayLike | None = None,
    histogram_mask: ArrayLike | None = None, min_area: float = 1.0,
    contour: str = "intensity", centroid: str = "intensity",
) -> BoundaryResult:
    """Extract one closed outer boundary from an intensity image.

    contour='intensity' traces a linearly interpolated isophote; 'binary' traces
    the threshold mask at 0.5. Dark features have I < threshold and bright
    features have I > threshold.

    selection chooses the largest area, longest contour or maximum overlap with
    previous_mask. A seed=(x,y) restricts candidates to contours enclosing that
    pixel centre. roi limits tracing and threshold estimation; histogram_mask
    limits only estimation. Open contours at invalid or image edges are rejected.

    centroid='intensity' weights original nonnegative intensities; 'geometric'
    uses polygon area and 'binary' uses pixel centres. Choose geometric or binary
    centroids for signed intensities. Enclosed invalid pixels raise.
    """
    a = _image(image)
    if foreground not in {"dark", "bright"} or selection not in {"largest", "longest", "overlap"}:
        raise ValueError("Invalid foreground or selection method.")
    if contour not in {"intensity", "binary"} or centroid not in {"intensity", "geometric", "binary"}:
        raise ValueError("Invalid contour or centroid method.")
    if not np.isfinite(min_area) or min_area < 0:
        raise ValueError("min_area must be finite and nonnegative (pixel squared).")
    valid = np.isfinite(a)
    if roi is not None:
        region = np.asarray(roi, bool)
        if region.shape != a.shape:
            raise ValueError("roi must have image shape.")
        valid &= region
    hmask = valid.copy()
    if histogram_mask is not None:
        hm = np.asarray(histogram_mask, bool)
        if hm.shape != a.shape:
            raise ValueError("histogram_mask must have image shape.")
        hmask &= hm
    info = None
    if threshold is None:
        info = threshold_intensity(a, method=method, bins=bins, bin_width=bin_width,
                                   histogram=histogram, location=threshold_location, mask=hmask)
        threshold = info.threshold
    if np.ndim(threshold) != 0 or not np.isfinite(threshold):
        raise ValueError("threshold must be a finite scalar.")
    threshold = float(threshold)
    foreground_mask = valid & ((a < threshold) if foreground == "dark" else (a > threshold))
    z = a if contour == "intensity" else foreground_mask.astype(float)
    level = threshold if contour == "intensity" else 0.5
    generator = contourpy.contour_generator(
        z=np.ma.array(z, mask=~valid), name="serial", line_type="Separate", corner_mask=False)
    candidates: list[tuple[NDArray, NDArray]] = []
    open_count = 0
    for path in generator.lines(level):
        if not np.array_equal(path[0], path[-1]):
            open_count += 1
            continue
        # ContourPy has high values on the left: low-intensity outer boundaries
        # are clockwise, bright and binary outer boundaries counterclockwise.
        signed = _signed_area(path)
        outer_sign = -1 if contour == "intensity" and foreground == "dark" else 1
        if signed * outer_sign <= 0 or abs(signed) < min_area:
            continue
        p = _polygon(path, canonical=True)
        m = polygon_mask(p, a.shape)
        if np.any(m):
            candidates.append((p, m))
    if seed is not None:
        s = np.asarray(seed, float)
        if s.shape != (2,) or not np.all(np.isfinite(s)) or np.any(s != np.floor(s)):
            raise ValueError("seed must be an integer pixel centre (x, y).")
        sx, sy = s.astype(int)
        if not (0 <= sx < a.shape[1] and 0 <= sy < a.shape[0]):
            raise ValueError("seed is outside the image.")
        candidates = [(p, m) for p, m in candidates if m[sy, sx] and foreground_mask[sy, sx]]
    if not candidates:
        raise BoundaryError(f"No closed {foreground} feature satisfies the selection ({open_count} open contours excluded).")
    if selection == "overlap":
        if previous_mask is None:
            raise ValueError("selection='overlap' requires previous_mask.")
        prev = np.asarray(previous_mask, bool)
        if prev.shape != a.shape:
            raise ValueError("previous_mask must have image shape.")
        scores = [int(np.count_nonzero(m & prev)) for _, m in candidates]
        if max(scores) == 0:
            raise BoundaryError("Feature has no overlap with the preceding accepted frame.")
    elif selection == "longest":
        scores = [len(p) for p, _ in candidates]
    else:
        scores = [polygon_area(p) for p, _ in candidates]
    p, m = candidates[int(np.argmax(scores))]
    if np.any(m & ~valid):
        raise BoundaryError("Selected outer boundary encloses invalid or excluded pixels.")
    yy, xx = np.nonzero(m)
    if centroid == "geometric":
        centre = polygon_centroid(p)
    elif centroid == "binary":
        centre = np.array([xx.mean(), yy.mean()])
    else:
        weights = a[m]
        if np.any(weights < 0) or weights.sum() <= 0 or not np.isfinite(weights.sum()):
            raise BoundaryError("Intensity centroid requires nonnegative intensities with positive finite sum; choose geometric or binary.")
        centre = np.array([np.average(xx, weights=weights), np.average(yy, weights=weights)])
    notes = []
    if open_count:
        notes.append(f"Excluded {open_count} open contours")
    filled = np.count_nonzero(m & ~foreground_mask)
    if filled:
        notes.append(f"Outer polygon contains {filled} pixels outside the strict threshold class (islands or boundary equality)")
    return BoundaryResult(p, m, centre, threshold, centroid, info, len(candidates), tuple(notes))


def get_convex_hull(points: ArrayLike) -> NDArray:
    """Qhull vertices, counterclockwise from lexicographically smallest (x, y).

    Returns a subset of the supplied points; no artificial jitter or smoothing.
    Input can be an unordered point cloud. Degenerate/collinear data raise.
    """
    p = _points(points)
    try:
        hull = ConvexHull(p)
    except QhullError as exc:
        raise BoundaryError("Convex hull requires at least three noncollinear points.") from exc
    return _polygon(p[hull.vertices], canonical=True)


def densify_boundary(points: ArrayLike, n_points: int = 100, *, endpoint: bool = True) -> NDArray:
    """Add midpoints to the longest edges until n_points is reached.

    Input vertices and their starting point are retained. Ties use the first
    longest edge. endpoint=True counts a repeated closing vertex.
    """
    p = _points(points)
    n = _integer(n_points, "n_points", 3 + int(endpoint)) - int(endpoint)
    if n < len(p):
        raise ValueError("n_points cannot discard original vertices; increase the target.")
    while len(p) < n:
        lengths = np.linalg.norm(np.roll(p, -1, axis=0) - p, axis=1)
        i = int(np.argmax(lengths))
        p = np.insert(p, i + 1, (p[i] + p[(i + 1) % len(p)]) / 2, axis=0)
    return np.vstack((p, p[0])) if endpoint else p


def resample_boundary(points: ArrayLike, n_points: int = 180, *, endpoint: bool = False) -> NDArray:
    """Sample uniformly in arc length along the closed polygon, from its first point.

    n_points includes the repeated endpoint if requested. Samples lie on the
    original edges; connecting samples can cut corners if vertices are missed.
    Use the original polygon for exact areas, perimeters and solver masks.
    """
    p = _points(points)
    n = _integer(n_points, "n_points", 3 + int(endpoint))
    loop = np.vstack((p, p[0]))
    s = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(loop, axis=0), axis=1))]
    if s[-1] <= 0:
        raise BoundaryError("Cannot sample a zero-length boundary.")
    target = np.linspace(0, s[-1], n, endpoint=endpoint)
    return np.column_stack([np.interp(target, s, loop[:, k]) for k in range(2)])


def convex_boundary_radial(
    points: ArrayLike, centre: ArrayLike | None = None, n_points: int = 180, *,
    method: str = "exact", endpoint: bool = False, legacy_padding: bool = False,
    return_polar: bool = False,
) -> NDArray | tuple[NDArray, NDArray, NDArray]:
    """Sample a convex polygon at equal angles from the positive x direction.

    method='exact' intersects rays with hull edges. method='linear' interpolates
    vertex radii and is an approximation to the exact hull. The centre must lie
    strictly inside the hull; its default is the area centroid.

    return_polar=True returns (xy, radii, angles_in_radians). endpoint=True
    includes 2*pi. With linear sampling, legacy_padding=True uses the second
    sorted angle at the right-hand periodic pad; the default uses the first.
    """
    p = _points(points)
    n = _integer(n_points, "n_points", 3 + int(endpoint))
    if method not in {"exact", "linear"} or (legacy_padding and method != "linear"):
        raise ValueError("Use method='exact'/'linear'; legacy_padding is linear only.")
    hull = get_convex_hull(p)
    # Reject a concave ordered boundary: radius sorting would hide its folds.
    if not np.isclose(polygon_area(p), polygon_area(hull), rtol=1e-10, atol=0):
        raise BoundaryError("Radial sampling requires an ordered convex polygon.")
    origin = polygon_centroid(hull) if centre is None else np.asarray(centre, float)
    if origin.shape != (2,) or not np.all(np.isfinite(origin)):
        raise ValueError("centre must be a finite (x, y) pair.")
    equations = ConvexHull(hull - origin).equations
    distances = equations[:, 2]
    tol = 64 * np.finfo(float).eps * np.max(np.ptp(hull, axis=0))
    if np.any(distances >= -tol):
        raise BoundaryError("Radial origin must be strictly inside the convex hull.")
    theta = np.linspace(0, 2 * np.pi, n, endpoint=endpoint)
    rays = np.column_stack((np.cos(theta), np.sin(theta)))
    if method == "exact":
        # Two-component dot products do not need a BLAS matrix multiplication.
        denominators = (rays[:, 0, None] * equations[None, :, 0]
                        + rays[:, 1, None] * equations[None, :, 1])
        ratios = np.full_like(denominators, np.inf)
        np.divide(-distances[None, :], denominators, out=ratios, where=denominators > 0)
        radii = np.min(ratios, axis=1)
    else:
        # Densification can repeat the closing vertex; preserve it only for
        # its literal seam convention, including second-angle padding.
        if legacy_padding:
            raw = np.asarray(points, float)
            p = raw if np.array_equal(raw[0], raw[-1]) else np.vstack((p, p[0]))
        delta = p - origin
        angles = np.mod(np.arctan2(delta[:, 1], delta[:, 0]), 2 * np.pi)
        radius = np.linalg.norm(delta, axis=1)
        order = np.argsort(angles, kind="stable")
        angles, radius = angles[order], radius[order]
        if not legacy_padding:
            angles, unique = np.unique(angles, return_index=True)
            radius = radius[unique]
        right = 1 if legacy_padding else 0
        theta_pad = np.r_[angles[-1] - 2 * np.pi, angles, angles[right] + 2 * np.pi]
        radius_pad = np.r_[radius[-1], radius, radius[right]]
        radii = np.interp(theta, theta_pad, radius_pad)
    xy = origin + radii[:, None] * rays
    if endpoint and not legacy_padding:
        xy[-1], radii[-1] = xy[0], radii[0]
    return (xy, radii, theta) if return_polar else xy


def ellipse_eccentricity(boundary: ArrayLike, *, spacing: ArrayLike = (1., 1.),
                         include_closing_sample: bool = False) -> float:
    """Calculate sqrt(1-b**2/a**2) from a least-squares fitted ellipse.

    Supply contour vertices. spacing=(sx,sy) converts their coordinates before
    fitting. Uneven vertex sampling can affect this descriptive estimate.
    By default the repeated closing vertex is counted once. Set
    include_closing_sample=True to retain its weight when fitting a sampled
    closed contour whose last sample explicitly repeats its first.
    """
    points = _polygon(boundary)
    supplied = np.asarray(boundary)
    if include_closing_sample and np.array_equal(supplied[0], supplied[-1]):
        points = np.vstack([points, supplied[0]])
    scale = np.asarray(spacing, float)
    if scale.shape != (2,) or not np.isfinite(scale).all() or np.any(scale <= 0):
        raise ValueError("spacing must contain positive finite (sx, sy).")
    if len(points) < 5:
        raise BoundaryError("An ellipse fit needs at least five vertices.")
    # Direct constrained least squares for ax²+bxy+cy²+dx+ey+f=0.
    # Translation and isotropic scaling condition the fit without changing
    # eccentricity. Eliminate the linear coefficients through a Schur
    # complement, then impose 4ac-b²>0 on the quadratic coefficients.
    points = (points-points.mean(axis=0))*scale
    points /= points.std()
    x, y = points.T
    quadratic = np.column_stack((x*x, x*y, y*y))
    linear = np.column_stack((x, y, np.ones(len(points))))
    # Use explicit reductions for the small ellipse-fit matrices.
    s1 = np.einsum("ni,nj->ij", quadratic, quadratic, optimize=False)
    s2 = np.einsum("ni,nj->ij", quadratic, linear, optimize=False)
    s3 = np.einsum("ni,nj->ij", linear, linear, optimize=False)
    constraint = np.array([[0., 0., 2.], [0., -1., 0.], [2., 0., 0.]])
    try:
        elimination = -np.linalg.solve(s3, s2.T)
        reduced = np.linalg.solve(constraint, s1+np.einsum("ij,jk->ik", s2, elimination, optimize=False))
        _, vectors = np.linalg.eig(reduced)
    except np.linalg.LinAlgError as exc:
        raise BoundaryError("The ellipse fit is singular.") from exc
    candidates = []
    for vector in vectors.T:
        # A real nonsymmetric eigensystem may be returned in complex storage.
        # Only numerically real vectors can define the required real ellipse.
        if np.max(np.abs(vector.imag)) > 1e-10*np.linalg.norm(vector):
            continue
        a, b, c = vector.real
        discriminant = 4*a*c-b*b
        if discriminant <= 0:
            continue
        coefficients = vector.real/np.sqrt(discriminant)
        d, e, f = np.einsum("ij,j->i", elimination, coefficients, optimize=False)
        a, b, c = coefficients
        matrix = np.array([[a, b/2], [b/2, c]])
        try:
            centre = -.5*np.linalg.solve(matrix, [d, e])
            level = float(np.einsum("i,ij,j->", centre, matrix, centre, optimize=False) + np.sum(np.array([d, e])*centre)+f)
            axes_squared = -level/np.linalg.eigvalsh(matrix)
        except np.linalg.LinAlgError:
            continue
        if not np.isfinite(axes_squared).all() or np.any(axes_squared <= 0):
            continue
        residual = (np.einsum("ij,j->i", quadratic, coefficients, optimize=False) +
                    np.einsum("ij,j->i", linear, np.array([d, e, f]), optimize=False))
        candidates.append((float(np.sum(residual**2)), axes_squared))
    if not candidates:
        raise BoundaryError("A finite real ellipse could not be fitted to the boundary.")
    _, axes_squared = min(candidates, key=lambda item: item[0])
    return float(np.sqrt(max(0., 1-axes_squared.min()/axes_squared.max())))


def get_bdry_parameters(
    boundary: ArrayLike, *, convex_boundary: ArrayLike | None = None,
    centre: ArrayLike | None = None, eccentricity_points: ArrayLike | None = None,
    spacing: ArrayLike = (1.0, 1.0),
) -> dict[str, float]:
    """Calculate polygon and hull shape measurements.

    Hull area and perimeter use exact vertices by default. Eccentricity uses
    principal directions and maximum projected boundary extents as semi-axes;
    ellipse_eccentricity provides a fitted-ellipse alternative.

    Without eccentricity_points, 180 angular hull samples are used. centre
    defaults to the polygon area centroid. spacing=(sx,sy) scales lengths and
    areas, and anisotropic spacing also affects dimensionless measurements.
    convexity_deficiency=(A-Ah)/A; area_excess_fraction=(Ah-A)/A.
    """
    p = _polygon(boundary)
    hull = get_convex_hull(p) if convex_boundary is None else _polygon(convex_boundary)
    origin = polygon_centroid(p) if centre is None else np.asarray(centre, float)
    if origin.shape != (2,) or not np.all(np.isfinite(origin)):
        raise ValueError("centre must be a finite (x, y) pair.")
    scale = np.asarray(spacing, float)
    if scale.shape != (2,) or np.any(~np.isfinite(scale)) or np.any(scale <= 0):
        raise ValueError("spacing must contain positive finite (sx, sy).")
    if eccentricity_points is None:
        epts = convex_boundary_radial(get_convex_hull(hull), origin, 180)
    else:
        epts = np.asarray(eccentricity_points, float)
        if epts.ndim != 2 or epts.shape[1] != 2 or len(epts) < 3 or not np.all(np.isfinite(epts)):
            raise ValueError("eccentricity_points must be a finite (n, 2) array.")
    centred = (epts - origin) * scale
    _, directions = np.linalg.eigh(centred.T @ centred / len(centred))
    axes = np.max(np.abs(centred @ directions), axis=0)
    ecc = np.sqrt(max(0.0, 1 - (axes.min() / axes.max()) ** 2))
    area, hull_area = polygon_area(p * scale), polygon_area(hull * scale)
    perimeter, hull_perimeter = curvelength(p * scale), curvelength(hull * scale)
    circularity = 4 * np.pi * area / perimeter**2
    hull_circularity = 4 * np.pi * hull_area / hull_perimeter**2
    return dict(
        area=area, hull_area=hull_area, perimeter=perimeter, hull_perimeter=hull_perimeter,
        eccentricity=float(ecc), solidity=area / hull_area,
        convexity_deficiency=(area - hull_area) / area,
        circularity=circularity, hull_circularity=hull_circularity,
        roughness=perimeter / (2 * np.sqrt(np.pi * area)),
        hull_roughness=hull_perimeter / (2 * np.sqrt(np.pi * hull_area)),
        circularity_ratio=circularity / hull_circularity,
        area_excess_fraction=(hull_area - area) / area,
    )


def WaLSA_ConvexHull(
    data: ArrayLike, *, time_axis: int = 0, threshold: ArrayLike | None = None,
    threshold_scope: str = "frame", method: str = "met", bins: int | str | ArrayLike = "fd",
    bin_width: float | None = None, histogram: str = "idl", threshold_location: str = "centre",
    foreground: str = "dark", selection: str = "largest", seed: ArrayLike | None = None,
    track: bool = True, roi: ArrayLike | None = None, histogram_mask: ArrayLike | None = None,
    min_area: float = 1.0, contour: str = "intensity", centroid: str = "intensity",
    sampling: str = "arclength", n_samples: int = 180, endpoint: bool = False,
    densify_points: int = 100, metrics_geometry: str = "exact",
    spacing: ArrayLike = (1.0, 1.0), errors: str = "raise",
) -> ConvexHullResult:
    """Measure intensity boundaries, hulls and shape properties for images or cubes.

    Input arrays use (y,x) or a cube with the selected time_axis. Supply a
    threshold directly, or choose the histogram-based method. threshold_scope
    selects per-frame or global estimation. roi limits the image region;
    histogram_mask limits threshold estimation.

    A seed selects the target. For tracked sequences, overlap with the last
    accepted mask selects each subsequent contour. n_samples and sampling control
    the stored outline; geometric metrics use exact hull vertices by default.
    spacing=(sx,sy) calibrates metric lengths and areas.

    errors='record' keeps failed frames with messages and NaN results. Inspect
    result.valid before using a sequence. Call result.save to write an archive.
    """
    a = np.asarray(data, float)
    if a.ndim == 2:
        cube = a[None, ...]
    elif a.ndim == 3:
        if isinstance(time_axis, bool) or not isinstance(time_axis, (int, np.integer)) or not -3 <= time_axis < 3:
            raise ValueError("time_axis must be an integer from -3 to 2.")
        cube = np.moveaxis(a, time_axis, 0)
    else:
        raise ValueError("data must be a 2-D image or a 3-D cube.")
    if cube.shape[0] == 0:
        raise ValueError("Cube must have at least one frame.")
    _image(cube[0])
    if threshold_scope not in {"frame", "global"} or errors not in {"raise", "record"}:
        raise ValueError("Use threshold_scope='frame'/'global' and errors='raise'/'record'.")
    if sampling not in {"arclength", "radial", "idl_radial"} or metrics_geometry not in {"exact", "idl_radial"}:
        raise ValueError("Invalid sampling or metrics_geometry.")
    if selection not in {"largest", "longest"}:
        raise ValueError("Initial selection must be 'largest' or 'longest'; track handles overlap.")
    n_samples = _integer(n_samples, "n_samples", 3 + int(endpoint))
    densify_points = _integer(densify_points, "densify_points", 4)
    scale = np.asarray(spacing, float)
    if scale.shape != (2,) or np.any(~np.isfinite(scale)) or np.any(scale <= 0):
        raise ValueError("spacing must contain positive finite (sx, sy).")
    nframes = len(cube)
    levels = None
    global_info = None
    if threshold is not None:
        t = np.asarray(threshold, float)
        if t.ndim == 0:
            levels = np.full(nframes, t.item())
        elif t.shape == (nframes,):
            levels = t.copy()
        else:
            raise ValueError("threshold must be scalar or have one value per frame.")
        if not np.all(np.isfinite(levels)):
            raise ValueError("Supplied thresholds must be finite.")
    elif threshold_scope == "global":
        hmask = np.ones(cube.shape[1:], bool)
        for region in (roi, histogram_mask):
            if region is not None:
                region = np.asarray(region, bool)
                if region.shape != hmask.shape:
                    raise ValueError("roi and histogram_mask must have image shape.")
                hmask &= region
        global_info = threshold_intensity(cube, method=method, bins=bins, bin_width=bin_width,
                                          histogram=histogram, location=threshold_location,
                                          mask=np.broadcast_to(hmask, cube.shape))
        levels = np.full(nframes, global_info.threshold)
    seeds = None if seed is None else np.asarray(seed, float)
    if seeds is not None and seeds.shape not in {(2,), (nframes, 2)}:
        raise ValueError("seed must be (x,y) or one pair per frame.")
    frames: list[HullFrame | None] = []
    messages: list[str | None] = []
    previous = None
    for i, frame in enumerate(cube):
        frame_seed = seeds
        if seeds is not None and seeds.ndim == 2:
            frame_seed = seeds[i]
        elif track and previous is not None:
            frame_seed = None
        try:
            original = extract_boundary(
                frame, threshold=None if levels is None else float(levels[i]), method=method,
                bins=bins, bin_width=bin_width, histogram=histogram, threshold_location=threshold_location,
                foreground=foreground, selection="overlap" if track and previous is not None else selection,
                seed=frame_seed, previous_mask=previous, roi=roi, histogram_mask=histogram_mask,
                min_area=min_area, contour=contour, centroid=centroid)
            if global_info is not None:
                original.threshold_result = global_info
            hull = get_convex_hull(original.boundary)
            dense = None
            if sampling == "idl_radial" or metrics_geometry == "idl_radial":
                dense = densify_boundary(hull, densify_points)
            if sampling == "arclength":
                samples = resample_boundary(hull, n_samples, endpoint=endpoint)
            else:
                samples = convex_boundary_radial(
                    hull if dense is None else dense, original.centroid, n_samples,
                    method="linear" if sampling == "idl_radial" else "exact",
                    endpoint=endpoint, legacy_padding=sampling == "idl_radial")
            metric_hull = None
            if metrics_geometry == "idl_radial":
                metric_hull = convex_boundary_radial(dense, original.centroid, 180,
                                                     method="linear", endpoint=True, legacy_padding=True)
            metrics = get_bdry_parameters(
                original.boundary, convex_boundary=metric_hull, centre=original.centroid,
                eccentricity_points=metric_hull, spacing=scale)
            metrics["pixel_count"] = int(original.mask.sum())
            frames.append(HullFrame(original, hull, samples, polygon_mask(hull, frame.shape),
                                    metrics, metrics_geometry))
            messages.append(None)
            previous = original.mask
        except (ThresholdError, BoundaryError) as exc:
            if errors == "raise":
                raise type(exc)(f"Frame {i}: {exc}") from exc
            frames.append(None)
            messages.append(str(exc))
    settings = dict(
        module="WaLSA_ConvexHull", input_time_axis=int(time_axis), threshold_scope=threshold_scope,
        method=method, bins=bins if isinstance(bins, str) else np.asarray(bins).tolist(),
        bin_width=None if bin_width is None else float(bin_width), histogram=histogram, threshold_location=threshold_location,
        foreground=foreground, selection=selection, track=bool(track),
        seed=None if seeds is None else seeds.tolist(), min_area=float(min_area),
        contour=contour, centroid=centroid, sampling=sampling, n_samples=n_samples,
        endpoint=bool(endpoint), densify_points=densify_points, metrics_geometry=metrics_geometry,
        spacing=scale.tolist(), errors=errors, supplied_threshold=threshold is not None,
        roi_used=roi is not None, histogram_mask_used=histogram_mask is not None,
        numpy_version=np.__version__, scipy_version=scipy.__version__, contourpy_version=contourpy.__version__,
    )
    return ConvexHullResult(tuple(frames), tuple(messages), tuple(cube.shape[1:]), settings)


def boundaries_to_idl(boundaries: list[ArrayLike | None] | tuple[ArrayLike | None, ...]) -> NDArray:
    """Pack (n,2) coordinate arrays into a NaN-padded (2,time,max_n) cube.

    Returns the cube and one vertex count per frame.
    """
    arrays = []
    for boundary in boundaries:
        p = np.empty((0, 2)) if boundary is None else np.asarray(boundary, float)
        if p.ndim != 2 or p.shape[1] != 2 or not np.all(np.isfinite(p)):
            raise ValueError("Each boundary must be a finite (n,2) array or None.")
        arrays.append(p)
    out = np.full((2, len(arrays), max((len(p) for p in arrays), default=0)), np.nan)
    for i, p in enumerate(arrays):
        out[:, i, :len(p)] = p.T
    return out


def boundaries_from_idl(boundary: ArrayLike, counts: ArrayLike | None = None) -> tuple[NDArray, ...]:
    """Unpack a (2,time,max_n) boundary cube into (n,2) coordinate arrays.

    Supply vertex counts, or use trailing all-NaN padding. Repeated closing
    vertices are retained. The axis order must match the stated shape.
    """
    a = np.asarray(boundary, float)
    if a.ndim != 3 or a.shape[0] != 2:
        raise ValueError("Boundary array must have shape (2, time, max_n).")
    lengths = None if counts is None else np.asarray(counts)
    if lengths is not None:
        if lengths.shape != (a.shape[1],) or not np.issubdtype(lengths.dtype, np.integer):
            raise ValueError("counts must be an integer vector with one entry per frame.")
        if np.any(lengths < 0) or np.any(lengths > a.shape[2]):
            raise ValueError("counts are outside the padded array bounds.")
    out = []
    for i in range(a.shape[1]):
        p = a[:, i, :].T
        n = int(lengths[i]) if lengths is not None else int(np.all(np.isfinite(p), axis=1).sum())
        if not np.all(np.isfinite(p[:n])) or (lengths is None and not np.all(np.isnan(p[n:]))):
            raise ValueError("Nonfinite data inside a boundary or non-trailing NaN padding.")
        out.append(p[:n].copy())
    return tuple(out)


def modal_assurance_criterion(
    u: ArrayLike, v: ArrayLike, mask: ArrayLike | None = None, *,
    mode_axis: int = -1, weights: ArrayLike | None = None, nan_policy: str = "raise",
    grid_u: tuple[ArrayLike, ...] | None = None,
    grid_v: tuple[ArrayLike, ...] | None = None,
) -> NDArray:
    """Calculate normalised squared inner products between spatial mode fields.

    Modes lie on mode_axis, last by default. Rows represent u modes and columns
    represent v modes. Both fields must share the same spatial grid. mask
    selects comparison points; weights supplies nonnegative quadrature weights.
    Optional grid_u/grid_v axes check exact coordinate agreement.

    nan_policy='raise' rejects nonfinite selected values. 'omit' uses one common
    finite support. 'idl' treats NaNs as zero independently in each field and
    rejects infinities. Empty support and zero-norm modes raise.
    """
    if nan_policy not in {"raise", "omit", "idl"}:
        raise ValueError("nan_policy must be 'raise', 'omit', or 'idl'.")
    a, b = np.asarray(u), np.asarray(v)
    if a.ndim < 2 or b.ndim != a.ndim:
        raise ValueError("Mode arrays need spatial and mode axes with matching dimensions.")
    a, b = np.moveaxis(a, mode_axis, -1), np.moveaxis(b, mode_axis, -1)
    if a.shape[:-1] != b.shape[:-1] or min(a.shape[-1], b.shape[-1]) == 0:
        raise ValueError("Mode arrays must share a spatial grid and contain modes.")
    shape = a.shape[:-1]
    if (grid_u is None) != (grid_v is None):
        raise ValueError("Supply both grid_u and grid_v, or neither.")
    if grid_u is not None:
        if len(grid_u) != len(shape) or len(grid_v) != len(shape):
            raise ValueError("Each grid needs one coordinate vector per spatial axis.")
        for size, gu, gv in zip(shape, grid_u, grid_v):
            gu, gv = np.asarray(gu), np.asarray(gv)
            if (gu.shape != (size,) or gv.shape != (size,)
                    or not np.isrealobj(gu) or not np.isrealobj(gv)
                    or not np.all(np.isfinite(gu)) or not np.all(np.isfinite(gv))):
                raise ValueError("Grid coordinates must be finite real vectors matching the spatial axes.")
            if not np.array_equal(gu, gv):
                raise ValueError("Mode grid coordinates differ; explicitly register the fields before MAC.")
    support = np.ones(shape, bool) if mask is None else np.asarray(mask, bool).copy()
    w = np.ones(shape) if weights is None else np.asarray(weights, float)
    if support.shape != shape or w.shape != shape:
        raise ValueError("mask and weights must match the spatial grid.")
    if np.any(~np.isfinite(w[support])) or np.any(w[support] < 0):
        raise ValueError("Selected weights must be finite and nonnegative.")
    support &= w > 0
    finite = np.all(np.isfinite(a), axis=-1) & np.all(np.isfinite(b), axis=-1)
    if nan_policy == "raise" and np.any(support & ~finite):
        raise ValueError("Nonfinite modes in comparison domain; use nan_policy='omit' explicitly.")
    if nan_policy == "omit":
        support &= finite
    if not np.any(support):
        raise ValueError("Empty common MAC support.")
    a, b = a[support].astype(complex), b[support].astype(complex)
    if nan_policy == "idl":
        if np.any(np.isinf(a)) or np.any(np.isinf(b)):
            raise ValueError("NaN-masked fields cannot contain infinities.")
        a = np.where(np.isnan(a), 0, a)
        b = np.where(np.isnan(b), 0, b)
    # Scale before products to avoid overflow for otherwise equivalent modes.
    sa, sb = np.max(np.abs(a), axis=0), np.max(np.abs(b), axis=0)
    if np.any(sa == 0) or np.any(sb == 0):
        raise ValueError("MAC is undefined for a zero-norm mode.")
    rootw = np.sqrt(w[support] / w[support].max())[:, None]
    a, b = a / sa * rootw, b / sb * rootw
    norm_a, norm_b = np.sum(np.abs(a)**2, axis=0), np.sum(np.abs(b)**2, axis=0)
    if np.any(norm_a == 0) or np.any(norm_b == 0):
        raise ValueError("MAC is undefined for a zero-norm weighted mode.")
    # Explicit reduction avoids spurious floating exception flags from some
    # Accelerate complex BLAS builds on large, otherwise finite mode fields.
    inner = np.einsum("pi,pj->ij", a.conj(), b, optimize=False)
    mac = np.abs(inner)**2 / (norm_a[:, None] * norm_b[None, :])
    return np.clip(mac.real, 0, 1)


def eigenspace_agreement(
    u: ArrayLike, v: ArrayLike, mask: ArrayLike | None = None, *,
    mode_axis: int = -1, weights: ArrayLike | None = None,
    nan_policy: str = "raise", grid_u: tuple[ArrayLike, ...] | None = None,
    grid_v: tuple[ArrayLike, ...] | None = None,
) -> NDArray:
    """Squared canonical correlations of two equal-dimensional modal spaces.

    Returns the squared cosines of the principal angles, in increasing order;
    the first value measures the least well-preserved direction in the space.
    Identical spaces give ones even if their individual basis vectors rotate.
    This is spatial agreement, not physical wave-energy retention. Use it as
    a supplement to MAC for a scientifically justified group of closely spaced
    eigenfunctions, rather than as a replacement for individual comparisons.

    Array, coordinate, mask and weighting conventions match
    ``modal_assurance_criterion``. Only 'raise' and common-support 'omit' NaN
    policies apply: a subspace needs one common inner product. The selected
    weighted columns must be linearly independent. No automatic grouping or
    mode pairing is performed.
    """
    if nan_policy not in {"raise", "omit"}:
        raise ValueError("Subspace comparison requires nan_policy='raise' or 'omit'.")
    # Apply the same domain/coordinate validation as individual MAC. Separate
    # orthonormalisation below removes basis scaling and within-space mixing.
    modal_assurance_criterion(u, v, mask, mode_axis=mode_axis, weights=weights,
                             nan_policy=nan_policy, grid_u=grid_u, grid_v=grid_v)
    a = np.moveaxis(np.asarray(u), mode_axis, -1)
    b = np.moveaxis(np.asarray(v), mode_axis, -1)
    if a.shape[-1] != b.shape[-1]:
        raise ValueError("Compare spaces with the same number of independent modes.")
    shape = a.shape[:-1]
    support = np.ones(shape, bool) if mask is None else np.asarray(mask, bool).copy()
    w = np.ones(shape) if weights is None else np.asarray(weights, float)
    support &= w > 0
    if nan_policy == "omit":
        support &= np.all(np.isfinite(a), axis=-1) & np.all(np.isfinite(b), axis=-1)
    rootw = np.sqrt(w[support]/w[support].max())[:, None]
    bases = []
    for fields in (a[support], b[support]):
        fields = fields / np.max(np.abs(fields), axis=0) * rootw
        left, singular, _ = np.linalg.svd(fields, full_matrices=False)
        tolerance = np.finfo(float).eps * max(fields.shape) * singular[0]
        if len(singular) < fields.shape[1] or np.any(singular <= tolerance):
            raise ValueError("The selected modal basis is rank deficient on the comparison domain.")
        bases.append(left)
    cross = np.einsum("pi,pj->ij", bases[0].conj(), bases[1], optimize=False)
    return np.sort(np.clip(np.linalg.svd(cross, compute_uv=False)**2, 0, 1))


def frequency_shifts(original: ArrayLike, convex: ArrayLike) -> NDArray:
    """100*(f_convex-f_original)/f_original for already paired frequencies.

    Both inputs must have equal shape and positive finite values in the same
    units (Hz or angular frequency). Laplacian eigenvalues are not frequencies;
    convert according to the solver's definition before calling this function.
    """
    a, b = np.asarray(original, float), np.asarray(convex, float)
    if a.shape != b.shape or np.any(~np.isfinite(a)) or np.any(~np.isfinite(b)) or np.any(a <= 0) or np.any(b <= 0):
        raise ValueError("Paired frequencies must have equal shape and positive finite values.")
    return 100 * (b - a) / a
