# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods: Jafarzadeh et al. (2013), A&A, 549, A116; doi:10.1051/0004-6361/201220089.
# Crocker & Grier (1996), J. Colloid Interface Sci., 179, 298–310; doi:10.1006/jcis.1996.0217.

"""Two-sided checks of measured bright-point cores in a single diagnostic."""
import numpy as np


def _two_lobes(mask, fine, coarse, radius, separation, min_dip, min_drop=0.0):
    """Return two measured basins only for an unambiguous resolved saddle.

    The finer image locates the watershed divide. The original residual
    supplies all weights and the original core limits the outer boundary.
    """
    from scipy import ndimage as ndi
    from skimage.segmentation import watershed

    peaks = mask & (fine > 0) & (fine == ndi.maximum_filter(fine, size=2*radius+1))
    markers, count = ndi.label(peaks, np.ones((3, 3)))
    if count != 2:
        return None, np.nan
    positions = np.asarray(ndi.maximum_position(fine, markers, [1, 2]))
    if np.linalg.norm(positions[0] - positions[1]) < separation:
        return None, np.nan
    labels = watershed(-fine, markers, mask=mask, connectivity=2)
    other = ndi.maximum_filter(np.where(labels == 2, fine, -np.inf), size=3)
    saddle = np.minimum(fine, other)[labels == 1].max()
    low = ndi.maximum(fine, markers, [1, 2]).min()
    dip = 1 - saddle / low
    if not np.isfinite(dip) or dip < min_dip or low-saddle < min_drop:
        return None, dip
    parts = []
    for label in (1, 2):
        y, x = np.nonzero(labels == label)
        if len(y) < 3:
            return None, dip
        weight = coarse[y, x]
        centre = np.average(np.column_stack((x, y)), axis=0, weights=weight)
        parts.append((centre, y, x, weight))
    return parts, dip


def _choice(parts, before, after, fraction, gates, margin):
    """Select a uniquely supported lobe using both adjacent exposures."""
    predicted = before + fraction*(after-before)
    ranked = []
    for i, (centre, *_) in enumerate(parts):
        if (np.linalg.norm(centre-before) <= gates[0] and
                np.linalg.norm(centre-after) <= gates[1]):
            ranked.append((np.linalg.norm(centre-predicted), i))
    ranked.sort()
    if not ranked or (len(ranked) == 2 and ranked[1][0]-ranked[0][0] <= margin):
        return None
    return ranked[0][1]


def _recheck(image, pixels, peak, cfg, valid, before, after, fraction, gates, margin, min_dip):
    """Use a fine image only to locate a divide within an existing core."""
    from dataclasses import replace
    from .filtering import filter_frame

    width = image.shape[1]
    y, x = np.divmod(pixels, width)
    radius = max(1, cfg.minimum_separation)
    halo = int(np.ceil(4*cfg.background_sigma)) if cfg.background_kind == 'gaussian' else cfg.background_width//2
    pad = max(halo, int(np.ceil(4*cfg.noise_sigma))) + radius
    x0, y0 = max(0, x.min()-pad), max(0, y.min()-pad)
    window = (slice(y0, y.max()+pad+1), slice(x0, x.max()+pad+1))
    # Include the entire support of both filters for every measured pixel.
    fine_sigma = 0.5 * (cfg.marker_sigma or cfg.noise_sigma)
    patch = filter_frame(image[window], replace(cfg, marker_sigma=fine_sigma),
                         None if valid is None else valid[window])
    mask = np.zeros(patch.valid.shape, bool)
    mask[y-y0, x-x0] = True
    parts, dip = _two_lobes(mask, patch.marker_image, patch.residual, radius,
                            max(3, cfg.minimum_separation, cfg.noise_sigma), min_dip,
                            cfg.prominence_noise*patch.noise_scale)
    if parts is None:
        return 'review', dip, None
    origin = np.array([x0, y0])
    pick = _choice(parts, before-origin, after-origin, fraction, gates, margin)
    if pick is None:
        return 'ambiguous', dip, None
    centre, iy, ix, weights = parts[pick]
    y, x = iy+y0, ix+x0
    chosen = (y*width+x).astype(np.int32)
    if peak not in chosen:
        # The detection identity and its contrast refer to the original seed.
        return 'ambiguous', dip, None
    centre = centre+origin
    delta = np.column_stack((x, y))-centre
    cov = (delta.T*weights)@delta/weights.sum()
    minor, major = np.linalg.eigvalsh(cov)
    if minor <= 0 or np.sqrt(major/minor) > cfg.maximum_aspect:
        return 'review', dip, None
    return 'split', dip, (chosen, centre, cov, weights.sum())


def _photometry(image, part, origin):
    """Measure raw intensity and both centroids on precisely the retained pixels."""
    pixels, centre, cov, mass = part
    y, x = np.divmod(pixels, image.shape[1])
    raw = np.asarray(image[y, x], float)
    raw_centre = np.full(2, np.nan)
    if raw.sum() > 0 and np.all(raw >= 0):
        raw_centre = np.average(np.column_stack((x, y)), axis=0, weights=raw)+origin
    minor, major = np.linalg.eigvalsh(np.cov(x, y, bias=True))
    small, large = np.linalg.eigvalsh(cov)
    return dict(x_px=centre[0]+origin[0], y_px=centre[1]+origin[1],
                area_px2=len(raw), min_I=raw.min(), median_I=np.median(raw),
                mean_I=raw.mean(), peak_I=raw.max(), sum_I=raw.sum(),
                raw_cog_x_px=raw_centre[0], raw_cog_y_px=raw_centre[1],
                eccentricity=np.sqrt(1-np.clip(minor/major, 0, 1)),
                cov_xx_px2=cov[0,0], cov_xy_px2=cov[0,1], cov_yy_px2=cov[1,1],
                mass=mass, radius_px=np.sqrt(np.trace(cov)),
                aspect_ratio=np.sqrt(large/small), deblended=True)


def refine(cube, detections, masks, assigned, cfg, linking, times, origin,
           valid_mask, area_ratio, position_radii, min_dip):
    """Inspect consecutive triplets from a frozen first pass, without bridging gaps.

    Return the original neighbours of each proposed revision for reciprocal
    verification after relinking. Detection IDs and row order never change.
    """
    base = assigned.sort_values(['track_id','frame'])
    ids = base.detection_id.to_numpy(int)
    t = base.frame.to_numpy(int)
    tracks = base.track_id.to_numpy(int)
    xy = base[['x_px','y_px']].to_numpy(float)-np.asarray(origin)
    areas = base.area_px2.to_numpy(float)
    cadence = np.median(np.diff(times)) if len(times)>1 else 1.
    detections['temporal_status'] = 'unchecked'
    for key in ('area_ratio_before','offset_before_px','saddle_dip'):
        detections[key] = np.nan
    consecutive = (np.diff(t)==1) & (tracks[:-1]==tracks[1:])
    proposals = {}
    for i in np.flatnonzero(consecutive[:-1] & consecutive[1:])+1:
        frame, index = t[i], ids[i]
        neighbours = [areas[i-1], areas[i+1]]
        if i >= 2 and consecutive[i-2]:
            neighbours.append(areas[i-2])
        if i+2 < len(ids) and consecutive[i+1]:
            neighbours.append(areas[i+2])
        area = np.median(neighbours)
        ratio = areas[i]/area
        steps = np.diff(times[frame-1:frame+2])
        fraction = steps[0]/steps.sum()
        predicted = xy[i-1]+fraction*(xy[i+1]-xy[i-1])
        offset = np.linalg.norm(xy[i]-predicted)
        detections.at[index,'area_ratio_before'] = ratio
        detections.at[index,'offset_before_px'] = offset
        if ratio < area_ratio and offset < position_radii*np.sqrt(area/np.pi):
            detections.at[index,'temporal_status'] = 'unchanged'
            continue
        peak = (round(detections.at[index,'peak_y_px']-origin[1])*cube.shape[2] +
                round(detections.at[index,'peak_x_px']-origin[0]))
        valid = valid_mask if valid_mask is None or valid_mask.ndim==2 else valid_mask[frame]
        status, dip, part = _recheck(cube[frame], masks[index], peak, cfg, valid,
                                    xy[i-1], xy[i+1], fraction, linking.max_step*steps/cadence,
                                    linking.margin, min_dip)
        detections.at[index,'saddle_dip'] = dip
        detections.at[index,'temporal_status'] = status
        if status == 'ambiguous':
            detections.at[index,'usable'] = False
        if part is not None:
            proposals[index] = (ids[i-1], ids[i+1], masks[index], detections.loc[index].copy())
            masks[index] = part[0]
            for key, value in _photometry(cube[frame], part, origin).items():
                detections.at[index,key] = value
    return proposals


def refine_and_link(cube, detections, masks, first, cfg, linking, clock, times_s,
                    origin, valid_mask, area_ratio, position_radii, min_dip):
    """Recheck assignments after changing a centre. Roll back unstable splits."""
    from .linking import link_sequence

    proposals = refine(cube, detections, masks, first[0], cfg, linking, clock, origin,
                       valid_mask, area_ratio, position_radii, min_dip)
    if not proposals and not (detections.temporal_status == 'ambiguous').any():
        assigned, links, events = first
        for key in ('temporal_status','area_ratio_before','offset_before_px','saddle_dip'):
            assigned[key] = detections[key].to_numpy()[assigned.detection_id.to_numpy(int)]
        return assigned, links, events
    while True:
        result = link_sequence(detections, linking, times_s=times_s)
        assigned = result[0]
        if not proposals:
            return result
        neighbours = {}
        ids = assigned.detection_id.to_numpy(int)
        tracks = assigned.track_id.to_numpy(int)
        for i in np.flatnonzero(tracks[:-2] == tracks[2:])+1:
            neighbours[ids[i]] = (ids[i-1], ids[i+1])
        failed = [k for k, item in proposals.items() if neighbours.get(k) != item[:2]]
        if not failed:
            return result
        for k in failed:
            _, _, masks[k], row = proposals.pop(k)
            detections.loc[k] = row
            detections.at[k,'temporal_status'] = 'review'
