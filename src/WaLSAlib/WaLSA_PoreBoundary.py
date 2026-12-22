# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods: Otsu (1979); doi:10.1109/TSMC.1979.4310076.
# Chan & Vese (2001); doi:10.1109/83.902291.
# Márquez-Neila et al. (2014); doi:10.1109/TPAMI.2013.106.

"""Intensity-defined pore boundaries with explicit feature-identity constraints.

The photospheric method combines percentile normalisation, three-class Otsu
initialisation, partial histogram equalisation, marker-controlled watershed
and morphological Chan--Vese evolution. A local-background alternative is
provided for low-contrast dark cores. The methods follow the boundary analysis
of Duckenfield et al. (2027, in prep.), *Analysing the highly irregular
boundaries of solar pores*.

Images are indexed (y, x), cubes (time, y, x), and returned vertices (x, y).
Integer coordinates denote native pixel centres. No spatial calibration,
image transpose or physical magnetic-boundary interpretation is inferred.
"""

from __future__ import annotations

from collections import deque
from dataclasses import asdict, dataclass
import json
from pathlib import Path
from typing import Callable

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy import ndimage as ndi
try:
    from skimage import draw, exposure, filters, measure, segmentation
    from skimage.registration import phase_cross_correlation
except ModuleNotFoundError as exc:
    if exc.name and exc.name.startswith("skimage"):
        raise ModuleNotFoundError("PoreBoundary requires scikit-image: pip install WaLSAlib") from exc
    raise

from .WaLSA_ConvexHull import (
    BoundaryError, BoundaryResult, extract_boundary, ellipse_eccentricity, get_bdry_parameters,
    _integer, _polygon, polygon_centroid, densify_boundary,
)

__all__ = [
    "CoreTrackingConfig", "BoundaryConfig", "PoreFrame", "PoreSequence", "normalise_intensity",
    "local_core_contrast", "segment", "segment_sequence", "boundary_movie",
    "extract_boundary", "BoundaryResult", "radial_signal", "RadialSignal",
]


@dataclass(frozen=True)
class CoreTrackingConfig:
    """Track persistent dark cores by matching frame-zero intensity templates.

    Centres are (x, y) pixel centres, target first. Each square template has
    side 2*patch_half_width+1; its centre can move up to search_radius pixels
    from the reference. A small quadratic displacement penalty resolves
    ambiguous matches. Median filtering suppresses isolated position jumps.
    """

    centres: tuple[tuple[int, int], ...]
    patch_half_widths: tuple[int, ...]
    search_radius: int = 6
    median_window: int = 5
    displacement_penalty: float = .001

    def __post_init__(self):
        if not self.centres or len(self.centres) != len(self.patch_half_widths):
            raise ValueError("Supply one template half-width per core centre.")
        for centre in self.centres:
            if len(centre) != 2 or any(not isinstance(v, (int, np.integer)) or isinstance(v, (bool, np.bool_)) for v in centre):
                raise ValueError("Core centres must be integer (x, y) pairs.")
        for width in self.patch_half_widths:
            _integer(width, "patch_half_width", 1)
        _integer(self.search_radius, "search_radius", 1)
        _integer(self.median_window, "median_window", 1)
        if self.median_window % 2 == 0:
            raise ValueError("median_window must be odd.")
        if not np.isfinite(self.displacement_penalty) or self.displacement_penalty < 0:
            raise ValueError("displacement_penalty must be finite and nonnegative.")


@dataclass(frozen=True)
class BoundaryConfig:
    """Image-based settings, expressed in native pixels unless stated otherwise.

    ``core_boxes`` contains inclusive (x_min, x_max, y_min, y_max) search
    boxes: the first identifies the target, subsequent boxes identify distinct
    neighbouring dark cores. Choose these from representative images.
    ``roi`` is (x_start, x_stop, y_start, y_stop), with exclusive stops; None
    uses the whole image. All boxes must lie strictly inside the ROI and must
    not overlap. Fixed boxes require the cores to remain within them.

    ``contrast='percentile'`` uses an intensity/CDF blend. ``'local'`` uses a
    robust annular background plane and a core-relative intensity coordinate
    (zero at the dark core, unity at the local background); no CDF blend is
    applied. Annulus and core radii must be appropriate to the image scale.

    ``temporal_strength`` is the weight of each registered neighbour relative
    to the current frame. The default 0.5 gives weights 1/4, 1/2, 1/4 in an
    interior frame. Updates are limited by ``temporal_band_px`` and watershed
    identity. Use registration_roi to select a textured registration region.
    With hole_policy='outer', retain the connected segmentation and measure
    its outer polygon even when the allowed region excludes interior islands;
    the segmentation and outer polygon can represent different interiors.

    temporal_mask_source='outer' uses the rasterised outline for symmetric
    temporal updates. temporal_method='propagate' instead uses a registered
    previous mask with current-image evolution, requiring core_tracking.
    New growth is constrained by current intensity support and watershed
    identity; the retained interior is bounded by the previous mask.
    refit_area_departures enables an isolated-area-departure check using
    registered neighbouring regions and a current-image contour refit.
    Temporal regularisation can attenuate genuine rapid boundary variability.
    """

    core_boxes: tuple[tuple[int, int, int, int], ...]
    roi: tuple[int, int, int, int] | None = None
    contrast: str = "percentile"
    percentiles: tuple[float, float] = (1., 99.)
    equalisation_weight: float = .20
    sigma_px: float = .7
    partition_sigma_px: float = 1.
    upscale: int = 2
    iterations: int = 80
    smoothing: int = 1
    lambda_inside: float = 2.
    annulus_px: tuple[float, float] = (25., 35.)
    core_radius_px: float = 4.
    core_threshold: float = .25
    core_support: float = .40
    temporal_strength: float = .5
    temporal_band_px: float = 1.
    registration_max_px: float = 2.
    registration_min_correlation: float = .8
    area_step_fraction: float = .20
    min_area_px2: float = 100.
    # Optional outline and temporal measurement conventions.
    hole_policy: str = "reject"
    registration_roi: tuple[int, int, int, int] | None = None
    temporal_mask_source: str = "segmentation"
    temporal_method: str = "symmetric"
    core_tracking: CoreTrackingConfig | None = None
    marker_radius_px: float = 3.
    update_iterations: int = 40
    refit_area_departures: bool = False
    refit_window: int = 11
    refit_area_fraction: float = .15
    refit_min_improvement: float = .02
    refit_min_neighbours: int = 3

    def __post_init__(self):
        # Fail before image processing if any numerical convention is invalid.
        for name, minimum in (("upscale", 1), ("iterations", 2), ("smoothing", 0)):
            value = getattr(self, name)
            if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < minimum:
                raise ValueError(f"{name} must be an integer >= {minimum}.")
        if self.iterations % 2:
            raise ValueError("iterations must be even to fix the morphology-cycle phase.")
        if self.contrast not in {"percentile", "local"}:
            raise ValueError("contrast must be 'percentile' or 'local'.")
        if len(self.percentiles) != 2 or not 0 <= self.percentiles[0] < self.percentiles[1] <= 100:
            raise ValueError("percentiles must be increasing within [0, 100].")
        if not np.isfinite(self.equalisation_weight) or not 0 <= self.equalisation_weight <= 1:
            raise ValueError("equalisation_weight must lie in [0, 1].")
        for name in ("sigma_px", "partition_sigma_px", "temporal_strength", "min_area_px2"):
            if not np.isfinite(getattr(self, name)) or getattr(self, name) < 0:
                raise ValueError(f"{name} must be finite and nonnegative.")
        for name in ("lambda_inside", "core_radius_px", "temporal_band_px", "registration_max_px", "area_step_fraction"):
            if not np.isfinite(getattr(self, name)) or getattr(self, name) <= 0:
                raise ValueError(f"{name} must be finite and positive.")
        if not np.isfinite(self.registration_min_correlation) or not 0 <= self.registration_min_correlation <= 1:
            raise ValueError("registration_min_correlation must lie in [0, 1].")
        if len(self.annulus_px) != 2 or not self.core_radius_px < self.annulus_px[0] < self.annulus_px[1] or not np.isfinite(self.annulus_px).all():
            raise ValueError("Annulus radii must be finite, increasing and beyond the core radius.")
        if not 0 < self.core_threshold < self.core_support < 1:
            raise ValueError("Require 0 < core_threshold < core_support < 1.")
        if self.hole_policy not in {"reject", "outer"}:
            raise ValueError("hole_policy must be 'reject' or 'outer'.")
        if self.temporal_mask_source not in {"segmentation", "outer"}:
            raise ValueError("temporal_mask_source must be 'segmentation' or 'outer'.")
        if self.temporal_method not in {"symmetric", "propagate"}:
            raise ValueError("temporal_method must be 'symmetric' or 'propagate'.")
        if self.temporal_mask_source == "outer" and self.hole_policy != "outer":
            raise ValueError("An outer temporal mask requires hole_policy='outer'.")
        if self.temporal_method == "propagate" and self.core_tracking is None:
            raise ValueError("Propagated contours require persistent core templates.")
        if self.temporal_method == "propagate" and self.refit_area_departures:
            raise ValueError("Local consensus refits require symmetric temporal measurements.")
        _integer(self.update_iterations, "update_iterations", 2)
        _integer(self.refit_window, "refit_window", 3)
        _integer(self.refit_min_neighbours, "refit_min_neighbours", 1)
        if self.update_iterations % 2 or self.refit_window % 2 == 0:
            raise ValueError("update_iterations must be even and refit_window odd.")
        if not np.isfinite(self.marker_radius_px) or self.marker_radius_px <= 0:
            raise ValueError("marker_radius_px must be positive and finite.")
        if not 0 <= self.refit_min_improvement < self.refit_area_fraction < 1:
            raise ValueError("Require 0 <= refit_min_improvement < refit_area_fraction < 1.")
        if not self.core_boxes:
            raise ValueError("Supply at least one target core search box.")


@dataclass
class PoreFrame:
    """One measured contour and its retained segmentation diagnostics.

    ``boundary`` is an unclosed (n, 2) outer polygon in native (x, y) pixels.
    ``mask`` samples its refined mask at native pixel centres. ``refined_mask``
    and ``allowed_region`` use the ROI at ``config.upscale`` sampling. ``seeds``
    are native integer (x, y) locations, target first. ``metrics`` use polygon
    area/perimeter in native pixel units. Flags require image-based inspection;
    they do not automatically discard, replace or interpolate a measurement.
    """

    boundary: NDArray
    mask: NDArray
    refined_mask: NDArray
    allowed_region: NDArray
    seeds: NDArray
    metrics: dict[str, float]
    diagnostics: dict[str, float | bool | str]
    flags: tuple[str, ...]


@dataclass
class PoreSequence:
    """Frame-preserving contours, registration results and extraction settings.

    ``shifts_yx[i]`` maps frame i into frame i+1. Failed registration pairs are
    retained but not used for temporal updates. Failed segmentation frames are
    None with a message, when errors='record'. No time steps are removed.
    """

    frames: tuple[PoreFrame | None, ...]
    messages: tuple[str | None, ...]
    shifts_yx: NDArray
    correlations: NDArray
    registration_valid: NDArray
    config: BoundaryConfig
    image_shape: tuple[int, int]
    cadence_s: float

    @property
    def valid(self) -> NDArray:
        return np.array([frame is not None for frame in self.frames])

    @property
    def elapsed_s(self) -> NDArray:
        return np.arange(len(self.frames)) * self.cadence_s

    def save(self, filename: str | Path) -> None:
        """Write coordinates, masks, quality flags and settings without pickle.

        Points are concatenated; offsets[i]:offsets[i+1] selects frame i.
        An empty span and False mask represent a failed frame; consult valid.
        Diagnostic dictionaries and settings use JSON, including library
        versions. No input images or machine-specific paths are stored.
        """
        import scipy
        import skimage

        lengths = [0 if f is None else len(f.boundary) for f in self.frames]
        offsets = np.r_[0, np.cumsum(lengths)]
        points = np.concatenate([f.boundary for f in self.frames if f is not None], axis=0) if offsets[-1] else np.empty((0, 2))
        settings = {"config": asdict(self.config), "cadence_s": self.cadence_s,
                    "numpy": np.__version__, "scipy": scipy.__version__, "scikit_image": skimage.__version__}
        np.savez_compressed(
            filename, schema_version=np.array(1), points=points, offsets=offsets,
            valid=self.valid, elapsed_s=self.elapsed_s,
            masks=np.stack([np.zeros(self.image_shape, bool) if f is None else f.mask for f in self.frames]),
            messages=np.array([m or "" for m in self.messages]),
            flags=np.array(["" if f is None else ";".join(f.flags) for f in self.frames]),
            diagnostics_json=np.array([json.dumps({} if f is None else {**f.diagnostics, "metrics": f.metrics}, default=np.generic.item) for f in self.frames]),
            shifts_yx=self.shifts_yx, correlations=self.correlations,
            registration_valid=self.registration_valid, settings_json=np.array(json.dumps(settings, default=np.generic.item)),
        )


def normalise_intensity(image: ArrayLike, percentiles=(1., 99.)) -> tuple[NDArray, float, float]:
    """Clip to percentile-scaled [0, 1], returning image, lower and upper levels.

    Positive affine gain/offset changes leave this coordinate unchanged, up to
    floating-point precision. Missing pixels and constant images are rejected.
    """
    image = np.asarray(image, dtype=float)
    if image.ndim != 2 or min(image.shape) < 5 or not np.isfinite(image).all():
        raise BoundaryError("Supply a finite 2-D image with both dimensions >= 5.")
    if len(percentiles) != 2 or not 0 <= percentiles[0] < percentiles[1] <= 100:
        raise ValueError("percentiles must be increasing within [0, 100].")
    lower, upper = np.percentile(image, percentiles)
    if upper <= lower:
        raise BoundaryError("The image has no usable percentile contrast.")
    return np.clip((image-lower)/(upper-lower), 0, 1), float(lower), float(upper)


def local_core_contrast(image: ArrayLike, centre: ArrayLike, *, annulus_px=(25., 35.), core_radius_px=4.) -> tuple[NDArray, dict]:
    """Return a dark-core-relative intensity coordinate and background diagnostics.

    ``centre`` is (x, y). Fit a plane with five iteratively reweighted least
    squares steps (Huber weights, tuning 1.5) in the annulus. With background B
    and core median deficit D, return J=1-(B-I)/D. A positive deficit is
    required. The full annulus must be inside the image. No magnetic surface
    or formation height is inferred from this intensity coordinate.
    """
    image = np.asarray(image, dtype=float)
    centre = np.asarray(centre, dtype=float)
    if image.ndim != 2 or not np.isfinite(image).all() or centre.shape != (2,) or not np.isfinite(centre).all():
        raise BoundaryError("Supply a finite image and finite (x, y) centre.")
    if len(annulus_px) != 2 or not 0 < core_radius_px < annulus_px[0] < annulus_px[1] or not np.isfinite(annulus_px).all():
        raise ValueError("Require finite 0 < core radius < inner annulus < outer annulus.")
    x, y = centre
    outer = annulus_px[1]
    if min(x, y, image.shape[1]-1-x, image.shape[0]-1-y) < outer:
        raise BoundaryError("The background annulus extends outside the image.")
    yy, xx = np.indices(image.shape)
    dx, dy = xx-x, yy-y
    radius = np.hypot(dx, dy)
    annulus = (radius >= annulus_px[0]) & (radius <= outer)
    design = np.column_stack((np.ones(annulus.sum()), dx[annulus], dy[annulus]))
    if len(design) < 6 or np.linalg.matrix_rank(design) < 3:
        raise BoundaryError("Insufficient annular pixels for a background plane.")
    values, weights = image[annulus], np.ones(annulus.sum())
    scale = 0.
    for _ in range(5):
        coef = np.linalg.lstsq(design*np.sqrt(weights[:, None]), values*np.sqrt(weights), rcond=None)[0]
        residual = values - np.einsum("ij,j->i", design, coef, optimize=False)
        scale = 1.4826*np.median(np.abs(residual-np.median(residual))) + 1e-8
        weights = np.minimum(1, 1.5*scale/np.maximum(np.abs(residual), 1e-10))
    background = coef[0]+coef[1]*dx+coef[2]*dy
    depth = float(np.median((background-image)[radius <= core_radius_px]))
    if depth <= 0 or not np.isfinite(depth):
        raise BoundaryError("No positive dark-core deficit relative to the background.")
    return 1-(background-image)/depth, {"core_depth": depth, "background_residual_mad": float(scale), "core_contrast_snr": depth/float(scale)}


def _roi(shape, config):
    ny, nx = shape
    roi = config.roi or (0, nx, 0, ny)
    for box in (roi, *config.core_boxes):
        if len(box) != 4 or any(isinstance(v, (bool, np.bool_)) or not isinstance(v, (int, np.integer)) for v in box):
            raise ValueError("ROI and core boxes must have four integer coordinates.")
    x0, x1, y0, y1 = roi
    if not (0 <= x0 < x1 <= nx and 0 <= y0 < y1 <= ny and min(x1-x0, y1-y0) >= 5):
        raise ValueError("ROI must lie inside the image and span at least five pixels per axis.")
    for i, (xa, xb, ya, yb) in enumerate(config.core_boxes):
        if not (x0 < xa <= xb < x1-1 and y0 < ya <= yb < y1-1):
            raise ValueError("Core boxes must lie strictly inside the ROI.")
        for xc, xd, yc, yd in config.core_boxes[:i]:
            if max(xa, xc) <= min(xb, xd) and max(ya, yc) <= min(yb, yd):
                raise ValueError("Core search boxes must not overlap.")
    if config.registration_roi is not None:
        box = config.registration_roi
        if len(box) != 4 or any(not isinstance(v, (int, np.integer)) or isinstance(v, (bool, np.bool_)) for v in box):
            raise ValueError("registration_roi must have four integer coordinates.")
        a, b, c, d = box
        if not (0 <= a < b <= nx and 0 <= c < d <= ny and min(b-a, d-c) >= 5):
            raise ValueError("registration_roi must lie inside the image and span at least five pixels per axis.")
    return roi


def _component(mask, seed):
    labels, _ = ndi.label(mask)
    if not labels[seed]:
        raise BoundaryError("The target anchor is outside the segmented component.")
    return labels == labels[seed]


def _closed_component(mask, allowed, seed, hole_policy="reject"):
    # Fill interior intensity islands, then restore watershed ownership and
    # connectivity. The outer-outline option retains any excluded holes.
    result = _component(ndi.binary_fill_holes(_component(mask, seed)) & allowed, seed)
    if hole_policy == "reject" and not np.array_equal(ndi.binary_fill_holes(result), result):
        raise BoundaryError("Feature-identity constraints leave an internal hole.")
    return result


def _finish(mask, allowed, seeds, config, shape, diagnostics, flags, *, prepared=False):
    x0, x1, y0, y1 = _roi(shape, config)
    scale = config.upscale
    seed = ((int(seeds[0, 1])-y0)*scale, (int(seeds[0, 0])-x0)*scale)
    if not prepared:
        mask = _closed_component(mask, allowed, seed, config.hole_policy)
    if not mask[seed] or ndi.label(mask)[1] != 1:
        raise BoundaryError("The target boundary must surround a connected core.")
    filled = ndi.binary_fill_holes(mask)
    if not np.array_equal(filled, mask):
        if config.hole_policy == "reject":
            raise BoundaryError("Feature-identity constraints leave an internal hole.")
        flags = (*flags, "internal_hole")
    contour = max(measure.find_contours(np.pad(filled, 1), .5), key=len)-1
    boundary = np.column_stack((contour[:, 1]/scale+x0, contour[:, 0]/scale+y0))
    if np.array_equal(boundary[0], boundary[-1]):
        boundary = boundary[:-1]
    # Signed shoelace orientation is normalised for downstream polygon tools.
    if np.sum(boundary[:, 0]*np.roll(boundary[:, 1], -1)-boundary[:, 1]*np.roll(boundary[:, 0], -1)) < 0:
        boundary = boundary[::-1]
    native = np.zeros(shape, bool)
    native[y0:y1, x0:x1] = mask[::scale, ::scale]
    if not native[int(seeds[0, 1]), int(seeds[0, 0])] or any(native[int(y), int(x)] for x, y in seeds[1:]):
        raise BoundaryError("The contour failed the target/neighbour anchor check.")
    metrics = get_bdry_parameters(boundary)
    # Retain both the boundary-extent and fitted-ellipse eccentricity estimates.
    metrics["idl_eccentricity"] = metrics["eccentricity"]
    metrics["eccentricity"] = ellipse_eccentricity(boundary)
    flags = list(flags)
    if len(seeds) > 1:
        enclosed = draw.polygon2mask(shape, boundary[:, ::-1])
        if any(enclosed[int(y), int(x)] for x, y in seeds[1:]):
            flags.append("foreign_marker_enclosed_by_outer_contour")
    if np.any(mask & ~allowed):
        flags.append("retained_pixels_outside_partition")
    if metrics["area"] < config.min_area_px2:
        flags.append("small_area")
    if any((mask[1].any(), mask[-2].any(), mask[:, 1].any(), mask[:, -2].any())):
        flags.append("roi_contact")
    edge = mask & ~ndi.binary_erosion(mask)
    contact = float(np.count_nonzero(mask & ndi.binary_dilation(~allowed))/max(edge.sum(), 1))
    diagnostics = {**diagnostics, "partition_contact_fraction": contact,
                   "eccentricity_method": "least_squares_ellipse"}
    if contact > .02:
        flags.append("partition_contact")
    return PoreFrame(boundary, native, mask, allowed, seeds, metrics, diagnostics, tuple(dict.fromkeys(flags)))


def segment(image: ArrayLike, config: BoundaryConfig) -> PoreFrame:
    """Measure the outline of one dark feature in an intensity image.

    Dark markers are selected inside the supplied boxes using the lowest 35%
    of smoothed intensities. A bright-background marker completes a watershed
    partition. Only the target basin is available to the active contour.
    Refined pixel centres coincide exactly with integer native centres.
    Area and perimeter are calculated from the measured polygon. For
    propagation settings, a single image uses the reference template centres
    as circular markers. Inspect quality flags over the original image.
    """
    tracked = None
    if config.temporal_method == "propagate":
        tracked = np.asarray(config.core_tracking.centres, dtype=int)
    state = _prepare_frame(image, config, tracked)
    return _independent(state, config, np.shape(image))


def _prepare_frame(image, config, tracked=None):
    norm, lower, upper = normalise_intensity(image, config.percentiles)
    roi = _roi(norm.shape, config)
    smooth = ndi.gaussian_filter(norm, config.partition_sigma_px)
    markers = np.zeros(norm.shape, dtype=np.int32)
    seeds, flags = [], []
    if tracked is not None:
        yy, xx = np.indices(norm.shape)
        for label, (x, y) in enumerate(tracked, 1):
            if not (roi[0] < x < roi[1]-1 and roi[2] < y < roi[3]-1):
                raise BoundaryError("Tracked core is outside the measurement ROI.")
            markers[(xx-x)**2+(yy-y)**2 <= config.marker_radius_px**2] = label
        seeds = np.asarray(tracked, dtype=int)
        if any(markers[y, x] != label for label, (x, y) in enumerate(seeds, 1)):
            raise BoundaryError("Tracked core markers overlap at a core centre.")
    else:
        for label, (xa, xb, ya, yb) in enumerate(config.core_boxes, 1):
            patch = smooth[ya:yb+1, xa:xb+1]
            iy, ix = np.unravel_index(np.argmin(patch), patch.shape)
            seeds.append((xa+ix, ya+iy))
            if iy in (0, yb-ya) or ix in (0, xb-xa):
                flags.append("anchor_search_edge")
            block = markers[ya:yb+1, xa:xb+1]
            block[patch <= np.quantile(patch, .35)] = label
            markers[ya+iy, xa+ix] = label
        seeds = np.asarray(seeds, dtype=int)
    diagnostics = {"normalisation_lower": lower, "normalisation_upper": upper}
    if config.contrast == "local":
        field, extra = local_core_contrast(image, seeds[0], annulus_px=config.annulus_px, core_radius_px=config.core_radius_px)
        diagnostics.update(extra, threshold_normalised=config.core_threshold)
        support = field <= config.core_support
        initial = field < config.core_threshold
        enhanced = np.clip((field-config.core_threshold)/(config.core_support-config.core_threshold), 0, 1)
        surface = ndi.gaussian_filter(field, config.partition_sigma_px)
        background = field > .85
    else:
        try:
            thresholds = filters.threshold_multiotsu(norm, classes=3, nbins=256)
        except ValueError as exc:
            raise BoundaryError("Three-class Otsu initialisation requires at least three intensity classes.") from exc
        weight = config.equalisation_weight
        enhanced = (1-weight)*norm + weight*exposure.equalize_hist(norm, nbins=256)
        surface, support = smooth, np.ones(norm.shape, bool)
        initial, background = norm < thresholds[0], norm > thresholds[1]
        diagnostics.update(threshold_normalised=float(thresholds[0]), threshold_raw=float(lower+thresholds[0]*(upper-lower)))
    markers[background & (markers == 0)] = len(seeds)+1
    if not np.any(markers == len(seeds)+1):
        raise BoundaryError("No bright-background pixels are available for watershed separation.")
    basins = segmentation.watershed(surface, markers, connectivity=1)
    allowed = (basins == 1) & support
    x0, x1, y0, y1 = roi
    scale = config.upscale
    yy, xx = np.meshgrid(np.arange((y1-y0-1)*scale+1)/scale+y0, np.arange((x1-x0-1)*scale+1)/scale+x0, indexing="ij")
    field = ndi.map_coordinates(ndi.gaussian_filter(enhanced, config.sigma_px), [yy, xx], order=1)
    region = ndi.map_coordinates(allowed.astype(float), [yy, xx], order=0) > .5
    initial = ndi.map_coordinates(initial.astype(float), [yy, xx], order=0) > .5
    seed = ((seeds[0, 1]-y0)*scale, (seeds[0, 0]-x0)*scale)
    region[[0, -1], :] = False
    region[:, [0, -1]] = False
    if not region[seed]:
        if tracked is None:
            raise BoundaryError("The target anchor is outside the allowed dark-core support.")
        region[seed] = True
    foreign = ndi.map_coordinates(((markers > 1) & (markers <= len(seeds))).astype(float), [yy, xx], order=0) > .5
    initial[seed] = True
    return field, region, initial, foreign, seed, seeds, diagnostics, flags


def _independent(state, config, shape):
    field, region, initial, foreign, seed, seeds, diagnostics, flags = state
    if config.temporal_method == "propagate":
        initial = _component(initial & region, seed)
    else:
        initial = _closed_component(initial & region, region, seed, config.hole_policy)
    tail = deque(maxlen=3)

    def constrain(level_set):
        level_set[~region] = 0
        level_set[seed] = 1
        tail.append(level_set.copy())

    # Use an even iteration count to maintain a fixed morphology-cycle phase
    # across repeated calls with the same smoothing configuration.
    mask = segmentation.morphological_chan_vese(
        field, config.iterations, init_level_set=initial, smoothing=config.smoothing,
        lambda1=config.lambda_inside, lambda2=1., iter_callback=constrain,
    ).astype(bool)
    change = float(np.count_nonzero(tail[-1] != tail[-3])/max(mask.sum(), 1))
    diagnostics["last_two_cycle_change"] = change
    if change > .01:
        flags.append("not_stable")
    return _finish(mask, region, seeds, config, shape, diagnostics, flags)


def _register(previous, current, config):
    x0, x1, y0, y1 = config.registration_roi or _roi(previous.shape, config)
    a = ndi.gaussian_filter(normalise_intensity(current, config.percentiles)[0][y0:y1, x0:x1], .8)
    b = ndi.gaussian_filter(normalise_intensity(previous, config.percentiles)[0][y0:y1, x0:x1], .8)
    if np.ptp(a) == 0 or np.ptp(b) == 0:
        return np.full(2, np.nan), 0., False
    shift, _, _ = phase_cross_correlation(a, b, upsample_factor=10, normalization=None)
    if not np.isfinite(shift).all():
        return shift, 0., False
    aligned = ndi.shift(b, shift, order=1, mode="nearest")
    margin = max(1, min(4, (min(a.shape)-3)//2))
    aa, bb = a[margin:-margin, margin:-margin].ravel(), aligned[margin:-margin, margin:-margin].ravel()
    score = float(np.corrcoef(aa, bb)[0, 1]) if min(aa.std(), bb.std()) > 0 else 0.
    valid = bool(np.isfinite(score) and np.max(np.abs(shift)) <= config.registration_max_px and score >= config.registration_min_correlation)
    return shift, score, valid


def _temporal(current, neighbours, config):
    scale = config.upscale
    def temporal_mask(frame):
        if config.temporal_mask_source == "outer":
            x0, _, y0, _ = _roi(frame.mask.shape, config)
            return draw.polygon2mask(frame.refined_mask.shape,
                                     (frame.boundary-[x0, y0])[:, ::-1]*scale)
        return frame.refined_mask
    mask = temporal_mask(current)
    distance = lambda m: ndi.distance_transform_edt(m)-ndi.distance_transform_edt(~m)
    total, weight = distance(mask), 1.
    for neighbour, shift in neighbours:
        total += config.temporal_strength*ndi.shift(distance(temporal_mask(neighbour)), shift*scale, order=1, mode="constant", cval=-100., prefilter=False)
        weight += config.temporal_strength
    inner = ndi.distance_transform_edt(mask) > config.temporal_band_px*scale
    outer = ndi.distance_transform_edt(~mask) <= config.temporal_band_px*scale
    candidate = (((total/weight > 0) & outer) | inner) & current.allowed_region
    x0, _, y0, _ = _roi(current.mask.shape, config)
    seed = ((current.seeds[0, 1]-y0)*scale, (current.seeds[0, 0]-x0)*scale)
    candidate[seed] = True
    rejected = False
    try:
        component = _component(candidate, seed)
        rejected = config.hole_policy == "outer" and bool(np.any(inner & ~component))
        candidate = _closed_component(component, current.allowed_region & outer, seed, config.hole_policy)
        rejected |= bool(np.any(inner & ~candidate))
    except BoundaryError:
        rejected = True
    if rejected:
        candidate = mask.copy()
    flags = [f for f in current.flags if f not in
             {"small_area", "roi_contact", "partition_contact", "internal_hole",
              "foreign_marker_enclosed_by_outer_contour", "retained_pixels_outside_partition"}]
    if rejected:
        flags.append("temporal_update_rejected")
    diagnostics = {**current.diagnostics, "temporal_update_rejected": rejected,
                   "baseline_iou": float(np.count_nonzero(mask & candidate)/np.count_nonzero(mask | candidate))}
    return _finish(candidate, current.allowed_region, current.seeds, config, current.mask.shape,
                   diagnostics, flags, prepared=config.hole_policy == "outer")


def segment_sequence(cube: ArrayLike, config: BoundaryConfig, *, time_axis=0,
                     cadence_s=1., temporal=True, errors="raise",
                     progress: Callable[[int, int], None] | None = None) -> PoreSequence:
    """Extract every frame with optional registered temporal regularisation.

    ``progress(completed, total)`` is called after each frame measurement.
    ``errors='record'`` records segmentation failures, retaining frame indices.
    Missing/failed frames are never interpolated here. Area steps larger than
    ``area_step_fraction`` flag both adjacent frames. Set temporal=False to disable contour
    regularisation; template positions can still be median filtered.
    Symmetric updates use both neighbouring
    frames; propagation evolves the registered preceding contour. Both can
    smooth real high-frequency motion. Unresolved local refits are flagged.
    A usable first image is required for persistent core templates. Propagation
    restarts with a current-image measurement when registration is rejected.
    """
    data = np.asarray(cube)
    if data.ndim != 3:
        raise ValueError("cube must have three axes; specify time_axis explicitly.")
    data = np.moveaxis(data, time_axis, 0)
    if not len(data) or min(data.shape[1:]) < 5:
        raise ValueError("cube must contain at least one image with dimensions >= 5.")
    if not np.isfinite(cadence_s) or cadence_s <= 0 or errors not in {"raise", "record"}:
        raise ValueError("cadence_s must be positive; errors must be 'raise' or 'record'.")
    _roi(data.shape[1:], config)
    from ._pore_temporal import track_cores, propagated_frame, refit_departures

    tracking = track_cores(data, config) if config.core_tracking is not None else None
    propagated = temporal and config.temporal_method == "propagate"
    frames, messages = [], []
    shifts = np.full((len(data)-1, 2), np.nan)
    scores = np.full(len(data)-1, np.nan)
    accepted = np.zeros(len(data)-1, bool)
    for i, image in enumerate(data):
        try:
            if config.temporal_method == "propagate":
                if propagated and i and frames[-1] is not None:
                    shifts[i-1], scores[i-1], accepted[i-1] = _register(data[i-1], image, config)
                    if accepted[i-1]:
                        frame = propagated_frame(image, config, tracking[0][i], frames[-1], shifts[i-1])
                    else:
                        frame = _independent(_prepare_frame(image, config, tracking[0][i]), config, image.shape)
                        frame.flags = (*frame.flags, "registration_unavailable", "tracking_reset")
                else:
                    frame = _independent(_prepare_frame(image, config, tracking[0][i]), config, image.shape)
                    if i and propagated:
                        frame.flags = (*frame.flags, "tracking_reset")
            else:
                frame = segment(image, config)
            if tracking is not None:
                frame.diagnostics["minimum_template_correlation"] = float(tracking[1][i].min())
                if tracking[2][i].any():
                    frame.flags = (*frame.flags, "template_search_edge")
                if tracking[1][i].min() < .5:
                    frame.flags = (*frame.flags, "low_template_correlation")
            frames.append(frame)
            messages.append(None)
        except BoundaryError as exc:
            if errors == "raise":
                raise BoundaryError(f"Frame {i}: {exc}") from exc
            frames.append(None)
            messages.append(str(exc))
        if progress is not None:
            progress(i+1, len(data))
    if temporal and not propagated and (config.temporal_strength > 0 or config.refit_area_departures):
        for i in range(len(data)-1):
            if frames[i] is not None and frames[i+1] is not None:
                shifts[i], scores[i], accepted[i] = _register(data[i], data[i+1], config)
        independent = tuple(frames)
        for i, current in enumerate(independent):
            if current is None:
                continue
            neighbours = []
            if i and accepted[i-1]:
                neighbours.append((independent[i-1], shifts[i-1]))
            if i+1 < len(data) and accepted[i]:
                neighbours.append((independent[i+1], -shifts[i]))
            if neighbours and config.temporal_strength > 0:
                try:
                    frames[i] = _temporal(current, neighbours, config)
                except BoundaryError:
                    # An invalid temporal candidate cannot replace a valid
                    # independent measurement.
                    current.flags = (*current.flags, "temporal_update_rejected")
            if (i and not accepted[i-1]) or (i+1 < len(data) and not accepted[i]):
                frames[i].flags = tuple(dict.fromkeys((*frames[i].flags, "registration_unavailable")))
        if config.refit_area_departures:
            frames = refit_departures(data, frames, independent, shifts, accepted, config, tracking)
    for i, (a, b) in enumerate(zip(frames[:-1], frames[1:])):
        if a is None or b is None:
            continue
        delta = abs(a.metrics["area"]-b.metrics["area"])/(.5*(a.metrics["area"]+b.metrics["area"]))
        if delta > config.area_step_fraction:
            for frame in (frames[i], frames[i+1]):
                frame.flags = tuple(dict.fromkeys((*frame.flags, "adjacent_area_change")))
    return PoreSequence(tuple(frames), tuple(messages), shifts, scores, accepted, config, tuple(data.shape[1:]), float(cadence_s))


@dataclass
class RadialSignal:
    """Radial distances sampled at common angles for a sequence of boundaries.

    ``radii`` and ``intersection_counts`` have shape (time, angle).
    ``angles_rad`` is the angular grid in radians, measured from positive x
    towards positive y. ``centres`` contains (x, y) reference positions in the
    input coordinate units; ``spacing`` converts input coordinates to the
    units of the radii. Invalid or missing frames retain their time indices
    with NaN radii and an explanatory message.
    """

    radii: NDArray
    angles_rad: NDArray
    centres: NDArray
    valid: NDArray
    messages: tuple[str | None, ...]
    intersection_counts: NDArray
    times_s: NDArray | None
    spacing: tuple[float, float]


def _radial_inputs(boundaries):
    if isinstance(boundaries, PoreSequence):
        return list(boundaries.frames), boundaries.elapsed_s, list(boundaries.messages)
    if isinstance(boundaries, (PoreFrame, BoundaryResult)):
        return [boundaries], None, [None]
    # A list of vertex pairs is a single polygon; ragged lists are sequences.
    try:
        array = np.asarray(boundaries, dtype=float)
    except (TypeError, ValueError):
        array = None
    if array is not None and array.ndim == 2 and array.shape[1] == 2:
        return [array], None, [None]
    frames = list(boundaries)
    if not frames:
        raise ValueError("Supply at least one boundary or a boundary sequence.")
    return frames, None, [None] * len(frames)


def _radial_origin(polygon, centre):
    points = polygon - centre
    following = np.roll(points, -1, axis=0)
    lengths = np.linalg.norm(following - points, axis=1)
    cross = points[:, 0]*following[:, 1] - points[:, 1]*following[:, 0]
    dot = np.sum(points*following, axis=1)
    tolerance = 64*np.finfo(float).eps*np.max(np.linalg.norm(points, axis=1))
    on_edge = (np.abs(cross) <= tolerance*lengths) & (dot <= 0)
    winding = np.arctan2(cross, dot).sum()
    if np.any(on_edge) or not np.isclose(abs(winding), 2*np.pi, rtol=0, atol=1e-8):
        raise BoundaryError("The radial reference centre must lie strictly inside the polygon.")
    return points, cross, dot, tolerance


def _radial_intersections(points, angles, tolerance, multiple):
    """Intersect each ray with the original polygon edges, merging vertex hits."""
    following = np.roll(points, -1, axis=0)
    edges = following - points
    lengths = np.linalg.norm(edges, axis=1)
    numerator = points[:, 0]*edges[:, 1] - points[:, 1]*edges[:, 0]
    epsilon = 64*np.finfo(float).eps
    endpoint_tolerance = epsilon + tolerance/lengths
    radii = np.empty(len(angles))
    counts = np.empty(len(angles), dtype=int)
    for i, angle in enumerate(angles):
        dx, dy = np.cos(angle), np.sin(angle)
        denominator = dx*edges[:, 1] - dy*edges[:, 0]
        cross_point = points[:, 0]*dy - points[:, 1]*dx
        parallel = np.abs(denominator) <= epsilon*lengths
        distance = np.divide(numerator, denominator, out=np.zeros_like(numerator), where=~parallel)
        fraction = np.divide(cross_point, denominator, out=np.zeros_like(numerator), where=~parallel)
        hit = (~parallel & (distance > tolerance) &
               (fraction >= -endpoint_tolerance) & (fraction <= 1+endpoint_tolerance))
        # A radial edge can coincide with a ray. Its two endpoints delimit
        # the overlapping interval and allow an explicit inner/outer choice.
        collinear = parallel & (np.abs(cross_point) <= tolerance)
        overlaps = np.r_[points[collinear, 0]*dx + points[collinear, 1]*dy,
                         following[collinear, 0]*dx + following[collinear, 1]*dy]
        hits = np.sort(np.r_[distance[hit], overlaps[overlaps > tolerance]])
        if not len(hits):
            raise BoundaryError(f"No boundary intersection at angle {angle:g} rad.")
        unique = hits[np.r_[True, np.diff(hits) > tolerance]]
        counts[i] = len(unique)
        if counts[i] > 1 and multiple == "raise":
            raise BoundaryError(f"Multiple boundary intersections at angle {angle:g} rad; "
                                "choose another centre or multiple='inner'/'outer'.")
        radii[i] = hits[-1] if multiple == "outer" else hits[0]
    return radii, counts


def _radial_linear(points, cross, dot, angles, tolerance):
    """Periodically interpolate vertex radii for a single-valued radial outline."""
    lengths = np.linalg.norm(np.roll(points, -1, axis=0)-points, axis=1)
    radii = np.linalg.norm(points, axis=1)
    radial_edges = (np.abs(cross) <= tolerance*lengths) & (dot > 0)
    if np.any(cross < -tolerance*lengths) or np.any(radial_edges):
        raise BoundaryError("Linear angular interpolation requires a single radius at each angle; "
                            "use method='exact' to select inner or outer intersections.")
    theta = np.mod(np.arctan2(points[:, 1], points[:, 0]), 2*np.pi)
    order = np.argsort(theta, kind="stable")
    theta, radii = theta[order], radii[order]
    theta = np.r_[theta[-1]-2*np.pi, theta, theta[0]+2*np.pi]
    radii = np.r_[radii[-1], radii, radii[0]]
    return np.interp(np.mod(angles, 2*np.pi), theta, radii), np.ones(len(angles), dtype=int)


def radial_signal(boundaries, *, n_angles: int = 360, angles_rad: ArrayLike | None = None,
                  endpoint: bool = False, centre: str | ArrayLike = "mean_centroid",
                  spacing: ArrayLike = 1., method: str = "exact", multiple: str = "raise",
                  densify_points: int | None = None, times_s: ArrayLike | None = None,
                  errors: str = "raise") -> RadialSignal:
    """Convert measured boundary coordinates to a radial signal r(theta, t).

    Supply one ordered simple (N, 2) polygon, a sequence of polygons (with
    variable vertex counts), a PoreFrame, a BoundaryResult or a PoreSequence.
    The output has shape (number of frames, number of angles), even for a
    single image. Angles start at positive x and increase towards positive y.
    Supply a custom increasing angle array in radians, or choose n_angles
    over one revolution and whether to include the endpoint at 2*pi.

    A common reference centre preserves displacements of the feature:
    'mean_centroid' uses the mean of the per-frame area centroids. Choose
    'frame_centroid' to follow each frame's area centroid, 'mean_vertices'
    to use the mean of equally densified closed polygons, or supply an (x, y)
    centre or one centre per frame. The reference centre must lie inside each
    measured polygon. Spacing is a positive scalar or (sx, sy) conversion
    from input coordinates to the units of the radii.

    'exact' intersects rays with the polygon's edges. Choose multiple='raise'
    (default), 'inner' or 'outer' when a ray crosses a boundary more than once;
    intersection counts are returned. 'linear' periodically interpolates
    vertex radii in angle and requires a single-valued radial outline.
    densify_points optionally subdivides the longest edges to the same
    number of points (including closure) in every frame. For mean_vertices,
    the default count is the largest closed polygon's vertex count.

    Missing boundaries remain NaN. Set errors='record' to also retain failed
    conversions as NaN frames with messages. Times in seconds are optional;
    a PoreSequence supplies its elapsed times by default. The conversion
    preserves the measured temporal variation of the radii.
    """
    if method not in {"exact", "linear"} or multiple not in {"raise", "inner", "outer"}:
        raise ValueError("Use method='exact'/'linear' and multiple='raise'/'inner'/'outer'.")
    if method == "linear" and multiple != "raise":
        raise ValueError("Inner and outer intersection choices require method='exact'.")
    if errors not in {"raise", "record"}:
        raise ValueError("errors must be 'raise' or 'record'.")
    if angles_rad is None:
        angles = np.linspace(0, 2*np.pi, _integer(n_angles, "n_angles", 3), endpoint=endpoint)
    else:
        angles = np.asarray(angles_rad, dtype=float)
        if angles.ndim != 1 or not len(angles) or not np.isfinite(angles).all() or np.any(np.diff(angles) <= 0):
            raise ValueError("angles_rad must be a nonempty, finite, strictly increasing array.")
        angles = angles.copy()
    scale = np.asarray(spacing, dtype=float)
    if scale.ndim == 0:
        scale = np.repeat(scale, 2)
    if scale.shape != (2,) or not np.isfinite(scale).all() or np.any(scale <= 0):
        raise ValueError("spacing must be a positive finite scalar or (sx, sy).")
    frames, default_times, messages = _radial_inputs(boundaries)
    count = len(frames)
    times = default_times if times_s is None else np.asarray(times_s, dtype=float)
    if times is not None:
        if times.shape != (count,) or not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
            raise ValueError("times_s must be finite and strictly increasing, one value per frame.")
        times = times.copy()
    vertex_mean = isinstance(centre, str) and centre == "mean_vertices"
    if isinstance(centre, str):
        if centre not in {"mean_centroid", "frame_centroid", "mean_vertices"}:
            raise ValueError("Choose centre='mean_centroid', 'frame_centroid', 'mean_vertices' or coordinates.")
        centres = np.full((count, 2), np.nan)
    else:
        centres = np.asarray(centre, dtype=float)
        if centres.shape == (2,) and np.isfinite(centres).all():
            centres = np.tile(centres, (count, 1))
        elif centres.shape != (count, 2):
            raise ValueError("centre must be a finite (x, y) pair or one (x, y) pair per frame.")
        centres = centres.copy()*scale
    polygons = [None] * count
    for i, frame in enumerate(frames):
        if frame is None:
            messages[i] = messages[i] or "Missing boundary."
            continue
        try:
            vertices = frame.boundary if isinstance(frame, (PoreFrame, BoundaryResult)) else frame
            polygons[i] = _polygon(np.asarray(vertices, float)*scale)
        except (ValueError, TypeError) as exc:
            if errors == "raise":
                raise BoundaryError(f"Frame {i}: {exc}") from exc
            messages[i] = str(exc)
    present = [i for i, polygon in enumerate(polygons) if polygon is not None]
    if densify_points is not None:
        densify_points = _integer(densify_points, "densify_points", 4)
    if present and (densify_points is not None or vertex_mean):
        minimum = max(len(polygons[i])+1 for i in present)
        target = minimum if densify_points is None else densify_points
        if target < minimum:
            raise ValueError(f"densify_points must be at least {minimum} to retain all vertices.")
        closed = [densify_boundary(polygons[i], target, endpoint=True) for i in present]
        for i, polygon in zip(present, closed):
            polygons[i] = polygon[:-1]
        if vertex_mean:
            centres[:] = np.mean([polygon.mean(axis=0) for polygon in closed], axis=0)
    if isinstance(centre, str) and centre != "mean_vertices" and present:
        centroids = np.array([polygon_centroid(polygons[i]) for i in present])
        centres[present] = centroids if centre == "frame_centroid" else centroids.mean(axis=0)
    radii = np.full((count, len(angles)), np.nan)
    intersections = np.zeros(radii.shape, dtype=int)
    valid = np.zeros(count, dtype=bool)
    for i in present:
        try:
            if not np.isfinite(centres[i]).all():
                raise BoundaryError("The radial reference centre must be finite.")
            points, cross, dot, tolerance = _radial_origin(polygons[i], centres[i])
            if method == "exact":
                values, hits = _radial_intersections(points, angles, tolerance, multiple)
            else:
                values, hits = _radial_linear(points, cross, dot, angles, tolerance)
        except BoundaryError as exc:
            if errors == "raise":
                raise BoundaryError(f"Frame {i}: {exc}") from exc
            messages[i] = str(exc)
            continue
        radii[i], intersections[i], valid[i] = values, hits, True
    centres[~valid] = np.nan
    return RadialSignal(radii, angles, centres/scale, valid, tuple(messages),
                        intersections, times, tuple(float(v) for v in scale))


def boundary_movie(cube: ArrayLike, result: PoreSequence, filename: str | Path, *,
                   fps=15, every=1, limits=None, cmap="gray", show_hull=True,
                   time_axis=0, dpi=100):
    """Save original images with measured contours and optional exact hulls.

    GIF uses Pillow; MP4 requires an installed FFmpeg executable. A fixed
    display scale is used: by default the 1st/99th percentiles of the first
    finite image. Display intensities are not histogram-equalised. ``every``
    subsamples only the movie; segmentation and timing remain unchanged.
    Yellow denotes the measured contour and cyan dashed its convex hull.
    """
    from matplotlib import animation, pyplot as plt
    from .WaLSA_ConvexHull import get_convex_hull

    data = np.asarray(cube)
    if data.ndim != 3:
        raise ValueError("cube must have three axes.")
    data = np.moveaxis(data, time_axis, 0)
    if len(data) != len(result.frames) or data.shape[1:] != result.image_shape:
        raise ValueError("Movie images must match the measured sequence.")
    if not isinstance(every, (int, np.integer)) or isinstance(every, bool) or every < 1 or not np.isfinite(fps) or fps <= 0:
        raise ValueError("every must be a positive integer and fps must be positive.")
    filename = Path(filename)
    if filename.suffix.lower() not in {".gif", ".mp4"}:
        raise ValueError("Choose a .gif or .mp4 filename.")
    if limits is None:
        finite = next((im for im in data if np.isfinite(im).all()), None)
        if finite is None:
            raise ValueError("No finite image is available for a display scale.")
        limits = np.percentile(finite, [1, 99])
    if len(limits) != 2 or not np.isfinite(limits).all() or limits[1] <= limits[0]:
        raise ValueError("limits must be two finite, increasing display levels.")
    writer = animation.PillowWriter(fps=fps) if filename.suffix.lower() == ".gif" else animation.FFMpegWriter(fps=fps)
    if filename.suffix.lower() == ".mp4" and not animation.writers.is_available("ffmpeg"):
        raise RuntimeError("MP4 export needs FFmpeg; use .gif for Pillow export.")
    figure, ax = plt.subplots(figsize=(6, 6))
    image_artist = ax.imshow(data[0], origin="lower", cmap=cmap, vmin=limits[0], vmax=limits[1])
    boundary_artist, = ax.plot([], [], color="yellow", lw=1.2, label="Measured boundary")
    hull_artist, = ax.plot([], [], color="cyan", ls="--", lw=1., label="Convex hull")
    ax.set(xlabel="x (pixel)", ylabel="y (pixel)")
    ax.legend(loc="lower right")
    try:
        with writer.saving(figure, str(filename), dpi=dpi):
            for i in range(0, len(data), every):
                image_artist.set_data(np.ma.masked_invalid(data[i]))
                frame = result.frames[i]
                for artist, polygon in ((boundary_artist, None if frame is None else frame.boundary),
                                        (hull_artist, None if frame is None or not show_hull else get_convex_hull(frame.boundary))):
                    closed = np.empty((0, 2)) if polygon is None else np.vstack((polygon, polygon[0]))
                    artist.set_data(closed[:, 0], closed[:, 1])
                status = result.messages[i] if frame is None else "; ".join(frame.flags)
                ax.set_title(f"Frame {i} | t = {result.elapsed_s[i]:.2f} s" + (f"\n{status}" if status else ""), fontsize=9)
                writer.grab_frame()
    finally:
        plt.close(figure)
    return filename
