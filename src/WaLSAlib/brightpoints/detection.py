# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods: Jafarzadeh et al. (2013), A&A, 549, A116; doi:10.1051/0004-6361/201220089.
# Crocker & Grier (1996), J. Colloid Interface Sci., 179, 298–310; doi:10.1006/jcis.1996.0217.

"""Locally scaled peak detection and marker-controlled intensity deblending."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from skimage.feature import peak_local_max
from skimage.morphology import h_maxima
from skimage.segmentation import watershed
from .filtering import filter_frame

@dataclass(frozen=True)
class DetectionConfig:
    """Spatial scales and acceptance criteria for one intensity diagnostic.

    Gaussian widths and curvature scales are in pixels. The two seed thresholds
    test different properties. seed_score uses local contrast, while
    prominence_noise requires a peak to rise above its surroundings in units
    of the frame's robust noise estimate. core_fraction sets the measured
    boundary inside each watershed basin. The surrounding background is fitted
    separately for each peak. An explicit local_background_radius in pixels
    overrides the automatically estimated sampling radius."""
    noise_sigma: float = 0.8
    marker_sigma: float | None = None
    background_sigma: float = 8.0
    background_kind: str = "gaussian"
    background_width: int = 27
    seed_score: float = 3.0
    prominence_noise: float = 2.5
    minimum_separation: int = 2
    core_fraction: float = 0.60
    maximum_aspect: float = 3.0
    minimum_curvature_ratio: float = 0.12
    scales: tuple = (1.5, 2.0, 3.0, 4.5, 6.0, 9.0)

    local_background_radius: int | None = None

    def validate(self):
        """Check smoothing scales, boundary fraction and shape limits before filtering."""
        r = self.local_background_radius
        if r is not None and (isinstance(r, bool) or not isinstance(r, (int, np.integer)) or r < 5):
            raise ValueError('local_background_radius must be an integer of at least five pixels.')
        finite = (self.noise_sigma, self.background_sigma, self.seed_score, self.prominence_noise,
                  self.core_fraction, self.maximum_aspect, self.minimum_curvature_ratio)
        if not np.isfinite(finite).all() or not (0 < self.noise_sigma < self.background_sigma):
            raise ValueError('Finite, positive smoothing scales with background_sigma > noise_sigma are required.')
        if not (0 < self.core_fraction < 1 and self.seed_score > 0 and self.prominence_noise > 0
                and self.maximum_aspect >= 1 and 0 <= self.minimum_curvature_ratio <= 1):
            raise ValueError('Invalid peak or shape gates.')
        if not isinstance(self.minimum_separation, (int, np.integer)) or self.minimum_separation < 1:
            raise ValueError('minimum_separation must be a positive integer.')
        if not isinstance(self.background_width, (int, np.integer)) or self.background_width < 3 or self.background_width % 2 != 1:
            raise ValueError('background_width must be odd and at least three.')
        if self.background_kind not in ('gaussian', 'boxcar'):
            raise ValueError('background_kind must be gaussian or boxcar.')
        if self.marker_sigma is not None and not (np.isfinite(self.marker_sigma) and 0 < self.marker_sigma <= self.noise_sigma):
            raise ValueError('marker_sigma must be positive and no coarser than measurement smoothing.')
        if not len(self.scales) or not np.isfinite(self.scales).all() or np.any(np.asarray(self.scales) <= 0) or np.any(np.diff(self.scales) <= 0):
            raise ValueError('scales must be positive, finite and strictly increasing.')


def _local_core(image, valid, basins, peak_y, peak_x, config, noise, preliminary_area):
    """Measure a fractional core above a local quadratic intensity background.

    The outer half of the patch radius samples the surroundings. Robust
    regression downweights bright neighbours and dark lanes in that annulus.
    A lightly smoothed image sets the boundary; photometry uses raw pixels.
    """
    r = config.local_background_radius
    if r is None:
        # Estimate the peak width before fitting the background. Three equivalent
        # radii place the inner edge of the annulus beyond this preliminary core.
        # A 12-pixel minimum provides surrounding samples for small peaks.
        r = max(12, int(np.ceil(3 * np.sqrt(preliminary_area / np.pi))))
    window = (slice(max(0, peak_y-r), peak_y+r+1), slice(max(0, peak_x-r), peak_x+r+1))
    basin = basins[window] == basins[peak_y, peak_x]
    yy, xx = np.indices(image[window].shape, dtype=float)
    xx = (xx + window[1].start - peak_x) / r
    yy = (yy + window[0].start - peak_y) / r
    distance2 = xx**2 + yy**2
    ring = valid[window] & (distance2 >= 0.25) & (distance2 <= 1)
    if ring.sum() < 18:
        return window, np.zeros_like(basin)
    basis = np.stack((np.ones_like(xx), xx, yy, xx*xx, xx*yy, yy*yy), axis=-1)
    design = basis[ring]
    values = image[window][ring]
    weights = np.ones_like(values)
    # Square-root Huber weights enter the weighted least-squares system.
    for _ in range(4):
        coeff, _, rank, _ = np.linalg.lstsq(design * weights[:, None], values * weights, rcond=None)
        if rank < design.shape[1]:
            return window, np.zeros_like(basin)
        errors = values - np.einsum("ij,j->i", design, coeff)
        scale = max(noise, 1.4826 * np.median(np.abs(errors - np.median(errors))))
        weights = 1 / np.sqrt(np.maximum(1, np.abs(errors) / (1.5 * scale)))
    excess = image[window] - np.einsum("ijk,k->ij", basis, coeff)
    support = basin & valid[window] & (distance2 < 1)
    near = support & (distance2 <= (2/r)**2)
    result = np.zeros_like(basin)
    if near.any():
        height = excess[near].max()
        if height > config.prominence_noise * noise:
            result = support & (excess >= config.core_fraction * height)
    return window, result


def detect_frame(image, config=DetectionConfig(), valid_mask=None):
    """Return records, disjoint masks and residual; photometry uses raw pixels.

    Residual contrast includes solar structure, so scores are not calibrated
    photon-noise significance. Watershed partitions measured peaks only; no
    temporally predicted peak is inserted into an unresolved image.
    """
    raw=np.asarray(image,dtype=float)
    c=config
    filtered=filter_frame(raw,c,valid_mask)
    residual=filtered.residual;marker_image=filtered.marker_image
    noise=filtered.noise_scale;score=filtered.contrast_score
    # Invalid-pixel support is excluded; neighbouring measurements retain a flag.
    invalid_near=ndi.distance_transform_edt(filtered.valid) <= 3*c.noise_sigma if not filtered.valid.all() else np.zeros(raw.shape,bool)
    prominent=h_maxima(marker_image,c.prominence_noise*noise)
    coords=peak_local_max(marker_image,min_distance=c.minimum_separation,threshold_abs=c.prominence_noise*noise,
                          labels=prominent.astype(np.uint8),exclude_border=False)
    coords=np.array([p for p in coords if score[tuple(p)]>=c.seed_score and residual[tuple(p)]>noise and filtered.valid[tuple(p)]],dtype=int).reshape(-1,2)
    markers=np.zeros(raw.shape,np.int32)
    for k,(y,x) in enumerate(coords,1):markers[y,x]=k
    foreground=(residual>noise)&filtered.valid
    basins=watershed(-residual,markers,mask=foreground,watershed_line=True)
    parents,_=ndi.label(foreground)
    # The scale-normalised negative Laplacian peaks near the size of a bright core.
    # The Hessian eigenvalues then distinguish a compact maximum from a ridge.
    # Only the values at measured peaks are used. Avoid retaining an entire
    # image for every scale and derivative on large fields.
    indices = tuple(coords.T)
    def hessian_at_peaks(field, scale):
        return tuple(ndi.gaussian_filter(field, scale, order=order)[indices]
                     for order in ((0, 2), (1, 1), (2, 0)))

    hessians = [hessian_at_peaks(residual, scale) for scale in c.scales]
    responses = np.array([-s*s*(h[0]+h[2]) for s,h in zip(c.scales,hessians)])
    marker_hessian = (None if c.marker_sigma is None
                      else hessian_at_peaks(marker_image, c.scales[0]))
    bounds = ndi.find_objects(basins, max_label=len(coords))
    # Measure at the marker scale to avoid broadening the footprint.
    local_image = (filtered.smoothed if c.marker_sigma is None
                   else filtered.marker_image + filtered.background)
    records=[];masks=[]
    for k,(py,px) in enumerate(coords,1):
        # Keep the connected fractional-peak region containing this marker.
        # The basin restricts its growth when neighbouring bright cores touch.
        # Count support inside the basin bounds, but keep the full annulus
        # for the background fit. Label only the fitted patch, in image order.
        box = bounds[k-1]
        if box is None:
            continue
        preliminary_area = np.count_nonzero((basins[box] == k) &
                                            (residual[box] >= 0.6 * residual[py, px]))
        window, component = _local_core(local_image, filtered.valid, basins, py, px,
                                        c, noise, preliminary_area)
        labels, _ = ndi.label(component)
        y0, x0 = window[0].start, window[1].start
        label = labels[py-y0, px-x0]
        if not label:
            continue
        y, x = np.nonzero(labels == label)
        if len(y) < 3:
            continue
        y += y0
        x += x0
        intensities = raw[y, x]
        total_intensity = float(intensities.sum())
        raw_cx = raw_cy = np.nan
        if total_intensity > 0 and np.all(intensities >= 0):
            raw_cx = float(np.dot(x, intensities) / total_intensity)
            raw_cy = float(np.dot(y, intensities) / total_intensity)
        # Eccentricity describes the binary footprint in the pixel grid.
        # Give each pixel equal weight so that a bright peak cannot round off an elongated mask.
        minor, major = np.linalg.eigvalsh(np.cov(x, y, bias=True))
        eccentricity = float(np.sqrt(1 - np.clip(minor / major, 0, 1)))
        w = residual[y, x]
        mass = w.sum()
        cx=float((x*w).sum()/mass);cy=float((y*w).sum()/mass)
        cov=np.array([[(w*(x-cx)**2).sum(),(w*(x-cx)*(y-cy)).sum()],
                      [(w*(x-cx)*(y-cy)).sum(),(w*(y-cy)**2).sum()]])/mass
        eigen=np.linalg.eigvalsh(cov)
        aspect=float(np.sqrt(eigen[-1]/max(eigen[0],1e-12)))
        scale_index=int(responses[:,k-1].argmax())
        # Mark close seeds on the detection scale, before the final core shrinks.
        near=np.hypot(coords[:,0]-py,coords[:,1]-px)<2.5*np.sqrt(preliminary_area/np.pi)
        same_parent=np.count_nonzero((parents[coords[:,0],coords[:,1]]==parents[py,px])&near)
        edge=bool(min(x.min(),y.min(),raw.shape[1]-1-x.max(),raw.shape[0]-1-y.max())<3*c.background_sigma)
        hxx,hxy,hyy=(a[k-1] for a in (hessians[scale_index] if marker_hessian is None else marker_hessian))
        curvature=np.linalg.eigvalsh([[hxx,hxy],[hxy,hyy]])
        curvature_ratio=float(abs(curvature[1]/curvature[0])) if curvature[1]<0 else 0.
        ridge=curvature_ratio<c.minimum_curvature_ratio
        invalid_contact=bool(invalid_near[y, x].any())
        extended=bool(aspect>c.maximum_aspect or scale_index==len(c.scales)-1 or ridge)
        records.append(dict(x_px=cx,y_px=cy,peak_x_px=int(px),peak_y_px=int(py),area_px2=len(x),
                            min_I=float(intensities.min()),median_I=float(np.median(intensities)),
                            mean_I=float(intensities.mean()),peak_I=float(intensities.max()),sum_I=total_intensity,
                            raw_cog_x_px=raw_cx,raw_cog_y_px=raw_cy,eccentricity=eccentricity,
                            cov_xx_px2=float(cov[0,0]),cov_xy_px2=float(cov[0,1]),cov_yy_px2=float(cov[1,1]),
                            residual_peak=float(residual[py,px]),mass=float(mass),radius_px=float(np.sqrt(np.trace(cov))),
                            aspect_ratio=aspect,curvature_scale_px=c.scales[scale_index] if marker_hessian is None else c.scales[0],curvature_ratio=curvature_ratio,ridge=bool(ridge),scale_px=c.scales[scale_index],contrast_score=float(score[py,px]),
                            deblended=bool(same_parent>1),edge=edge,extended=extended,invalid_contact=invalid_contact,usable=not(edge or extended or invalid_contact)))
        masks.append((y*raw.shape[1]+x).astype(np.int32))
    return records,masks,residual


def detect_sequence(cube,config=DetectionConfig(),origin=(0,0),valid_mask=None):
    """Return candidate measurements and disjoint masks for a (time, y, x) cube.

    origin is the full-field (x, y) coordinate of the first cutout pixel.
    Only tabulated positions acquire that offset. Mask indices always refer
    to the flattened cutout image for the recorded frame.
    """
    if getattr(cube,'ndim',None)!=3 or min(cube.shape[1:])<3:
        raise ValueError('cube must have shape [time,y,x].')
    if len(origin)!=2 or not np.isfinite(origin).all():raise ValueError('origin must be finite (x,y).')
    if valid_mask is not None and (valid_mask.shape not in (cube.shape,cube.shape[1:]) or valid_mask.dtype!=bool):
        raise ValueError('valid_mask must be boolean [y,x] or [time,y,x].')
    config.validate()
    rows=[];masks=[]
    for t,image in enumerate(cube):
        mask=None if valid_mask is None else valid_mask if valid_mask.ndim==2 else valid_mask[t]
        records,frame_masks,_=detect_frame(image,config,mask)
        for row,mask in zip(records,frame_masks):
            row.update(frame=t,detection_id=len(rows))
            row['x_px']+=origin[0];row['y_px']+=origin[1]
            row['peak_x_px']+=origin[0];row['peak_y_px']+=origin[1]
            row['raw_cog_x_px']+=origin[0];row['raw_cog_y_px']+=origin[1]
            rows.append(row);masks.append(mask)
    columns=['x_px','y_px','peak_x_px','peak_y_px','area_px2','min_I','median_I','mean_I','peak_I','sum_I','raw_cog_x_px','raw_cog_y_px','eccentricity','cov_xx_px2','cov_xy_px2','cov_yy_px2','residual_peak','mass','radius_px',
             'aspect_ratio','curvature_scale_px','curvature_ratio','ridge','scale_px','contrast_score','deblended','edge','extended','invalid_contact','usable','frame','detection_id']
    return pd.DataFrame(rows,columns=columns),masks
