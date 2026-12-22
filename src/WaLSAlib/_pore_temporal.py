# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods: Duckenfield et al. (2027, in prep.).

"""Registered, image-constrained temporal contour measurements."""

import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from skimage import draw, feature, graph, segmentation

from .WaLSA_PoreBoundary import (
    BoundaryError, _component, _finish, _independent, _prepare_frame, _roi,
    normalise_intensity,
)


def track_cores(data, config):
    """Match fixed intensity templates and retain their correlation diagnostics."""
    tracking = config.core_tracking
    reference = ndi.gaussian_filter(normalise_intensity(data[0], config.percentiles)[0], .8)
    radius = tracking.search_radius
    templates = []
    ny, nx = reference.shape
    for (x, y), half in zip(tracking.centres, tracking.patch_half_widths):
        margin = half + radius
        if not (margin <= x < nx-margin and margin <= y < ny-margin):
            raise ValueError("Core template and search region must lie inside the image.")
        templates.append(reference[y-half:y+half+1, x-half:x+half+1])
    positions, scores, edges = [], [], []
    for image in data:
        try:
            norm = ndi.gaussian_filter(normalise_intensity(image, config.percentiles)[0], .8)
        except BoundaryError:
            positions.append(tracking.centres)
            scores.append([0.] * len(templates))
            edges.append([True] * len(templates))
            continue
        frame_positions, frame_scores, frame_edges = [], [], []
        for (x, y), half, template in zip(tracking.centres, tracking.patch_half_widths, templates):
            margin = half + radius
            patch = norm[y-margin:y+margin+1, x-margin:x+margin+1]
            correlation = feature.match_template(patch, template)
            yy, xx = np.indices(correlation.shape)
            objective = correlation - tracking.displacement_penalty*((yy-radius)**2+(xx-radius)**2)
            iy, ix = np.unravel_index(np.argmax(objective), objective.shape)
            frame_positions.append((x+ix-radius, y+iy-radius))
            frame_scores.append(float(correlation[iy, ix]))
            frame_edges.append(iy in (0, 2*radius) or ix in (0, 2*radius))
        positions.append(frame_positions)
        scores.append(frame_scores)
        edges.append(frame_edges)
    return (ndi.median_filter(np.asarray(positions), size=(tracking.median_window, 1, 1), mode="nearest"),
            np.asarray(scores), np.asarray(edges))


def _connect_retained(candidate, inner, prior, field, seed, permitted):
    """Reconnect retained interior components through permitted image pixels."""
    mask = candidate.copy()
    restored = 0
    for _ in range(12):
        labels, _ = ndi.label(mask)
        main = labels[seed]
        if not main:
            break
        disconnected = np.unique(labels[inner & (labels != main)])
        disconnected = disconnected[disconnected != 0]
        if not len(disconnected):
            return _component(mask, seed), restored
        target = np.argwhere(labels == disconnected[0])
        source = np.argwhere(labels == main)
        distance, nearest = cKDTree(source).query(target)
        j = int(np.argmin(distance))
        cost = 1+2*np.clip(field, 0, 2)
        cost[~permitted] = 1e6
        cost[prior] *= .5
        path, _ = graph.route_through_array(cost, tuple(source[nearest[j]]), tuple(target[j]),
                                            fully_connected=False, geometric=True)
        path = np.asarray(path)
        mask[path[:, 0], path[:, 1]] = True
        restored += len(path)
        if np.any(mask & ~permitted):
            break
    return prior.copy(), -1


def propagated_frame(image, config, positions, previous, shift):
    """Evolve the registered previous outline within a bounded displacement band."""
    state = _prepare_frame(image, config, positions)
    field, allowed, initial, foreign, seed, seeds, diagnostics, flags = state
    scale = config.upscale
    prior = ndi.shift(previous.refined_mask.astype(float), shift*scale, order=0,
                      mode="constant", cval=0) > .5
    prior[seed] = True
    prior = _component(prior, seed)
    if prior.sum()/scale**2 < config.min_area_px2:
        result = _independent(state, config, image.shape)
        result.flags = (*result.flags, "tracking_reset")
        result.diagnostics.update(bridge_pixels=0, image_conflict_fraction=1., prior_iou=0.)
        return result

    width = config.temporal_band_px*scale
    inner = (ndi.distance_transform_edt(prior) > width) & ~foreign
    outer = (ndi.distance_transform_edt(~prior) <= width) & ~foreign
    outer[[0, -1], :] = False
    outer[:, [0, -1]] = False
    growth = (allowed | prior) & outer

    def constrain(level_set):
        level_set[~growth] = 0
        level_set[inner] = 1
        level_set[seed] = 1

    candidate = segmentation.morphological_chan_vese(
        field, config.update_iterations, init_level_set=prior, smoothing=config.smoothing,
        lambda1=config.lambda_inside, lambda2=1., iter_callback=constrain,
    ).astype(bool)
    candidate = (candidate & growth) | inner
    candidate[seed] = True
    candidate, restored = _connect_retained(candidate, inner, prior, field, seed, growth | inner)
    if np.any(candidate & ~outer) or ndi.label(candidate)[1] != 1:
        # The previous outline cannot be retained consistently with identity.
        result = _independent(state, config, image.shape)
        result.flags = (*result.flags, "tracking_reset")
        return result
    conflict = float(np.mean(~allowed[inner])) if inner.any() else 0.
    diagnostics.update(bridge_pixels=restored, image_conflict_fraction=conflict,
                       prior_iou=float((candidate & prior).sum()/(candidate | prior).sum()))
    if restored:
        flags.append("topology_connection_retained")
    if conflict > .05:
        flags.append("image_prior_disagreement")
    return _finish(candidate, allowed, seeds, config, image.shape, diagnostics, flags, prepared=True)


def refit_departures(data, frames, independent, shifts, accepted, config, tracking):
    """Refit isolated area departures using registered neighbouring regions.

    Only the current image supplies intensities. A registered majority region
    and outline initialise the refit; distinct companion seeds are excluded.
    Acceptance requires a reduction in the local median-area departure.
    """
    result = list(frames)
    area = np.array([np.nan if frame is None else frame.metrics["area"] for frame in frames])
    half = config.refit_window//2
    windows = np.lib.stride_tricks.sliding_window_view(np.pad(area, half, mode="edge"), config.refit_window)
    if not np.isfinite(area).any():
        return result
    median = np.array([np.nanmedian(w) if np.isfinite(w).any() else np.nan for w in windows])
    departure = np.abs(area-median)/median
    bad = departure > config.refit_area_fraction
    positions = np.vstack([np.zeros((1, 2)), np.cumsum(np.where(accepted[:, None], shifts, 0.), axis=0)])
    x0, _, y0, _ = _roi(data.shape[1:], config)
    scale = config.upscale
    for f in np.flatnonzero(bad):
        current = frames[f]
        neighbours = [j for j in range(max(0, f-half), min(len(frames), f+half+1))
                      if j != f and frames[j] is not None and not bad[j]
                      and np.all(accepted[min(j, f):max(j, f)])]
        current.diagnostics["baseline_area_departure"] = float(departure[f])
        current.diagnostics["refit_neighbour_count"] = len(neighbours)
        if len(neighbours) < config.refit_min_neighbours:
            current.flags = (*current.flags, "unresolved_area_departure")
            continue
        regions, outlines = [], []
        for j in neighbours:
            delta = (positions[f]-positions[j])*scale
            outline = draw.polygon2mask(current.refined_mask.shape,
                                        (frames[j].boundary-[x0, y0])[:, ::-1]*scale)
            regions.append(ndi.shift(independent[j].allowed_region.astype(float), delta, order=0, cval=0) > .5)
            outlines.append(ndi.shift(outline.astype(float), delta, order=0, cval=0) > .5)
        region = np.mean(regions, axis=0) >= .5
        initial = np.mean(outlines, axis=0) >= .5
        region[[0, -1], :] = False
        region[:, [0, -1]] = False
        try:
            field, _, _, _, seed, seeds, diagnostics, flags = _prepare_frame(data[f], config)
            companions = seeds[1:] if tracking is None else tracking[0][f, 1:]
            for x, y in companions:
                iy, ix = int((y-y0)*scale), int((x-x0)*scale)
                if 0 <= iy < region.shape[0] and 0 <= ix < region.shape[1]:
                    region[iy, ix] = False
            region[seed] = True
            initial[seed] = True
            initial &= region

            def constrain(level_set):
                level_set[~region] = 0
                level_set[seed] = 1

            candidate = segmentation.morphological_chan_vese(
                field, config.iterations, init_level_set=initial, smoothing=config.smoothing,
                lambda1=config.lambda_inside, lambda2=1., iter_callback=constrain,
            ).astype(bool)
            candidate = _component(ndi.binary_fill_holes(_component(candidate, seed)) & region, seed)
            measured = _finish(candidate, region, np.vstack([seeds[0], companions]), config,
                               data.shape[1:], {**current.diagnostics, **diagnostics},
                               [flag for flag in current.flags if flag not in
                                {"small_area", "roi_contact", "partition_contact", "internal_hole",
                                 "foreign_marker_enclosed_by_outer_contour", "retained_pixels_outside_partition"}],
                               prepared=True)
            after = abs(measured.metrics["area"]-median[f])/median[f]
            if after < departure[f]-config.refit_min_improvement and measured.metrics["area"] > config.min_area_px2:
                measured.flags = (*measured.flags, "current_image_continuity_refit")
                measured.diagnostics["refit_area_departure"] = float(after)
                result[f] = measured
                continue
        except BoundaryError:
            pass
        current.flags = (*current.flags, "unresolved_area_departure")
    return result
