# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods: Jafarzadeh et al. (2013), A&A, 549, A116; doi:10.1051/0004-6361/201220089.
# Crocker & Grier (1996), J. Colloid Interface Sci., 179, 298–310; doi:10.1006/jcis.1996.0217.

"""Inspectable Gaussian/background filtering with explicit valid-pixel support."""
from dataclasses import dataclass
import numpy as np
from scipy import ndimage as ndi


@dataclass(frozen=True)
class FilteredFrame:
    """Intermediate images on the input pixel grid.

    residual is smoothed intensity minus the broad background. marker_image
    can use a finer smoothing scale for peak separation. contrast_score is
    dimensionless and noise_scale has the input intensity units."""
    smoothed: np.ndarray
    background: np.ndarray
    residual: np.ndarray
    marker_image: np.ndarray
    contrast_score: np.ndarray
    valid: np.ndarray
    noise_scale: float


def mad(values):
    """Return the median absolute deviation scaled to Gaussian standard deviation."""
    return float(1.4826 * np.median(np.abs(values - np.median(values))))


def filter_frame(image, config, valid_mask=None):
    """Return all filter components without modifying the input.

    Masked filtering divides weighted intensity by the filtered valid support.
    Invalid pixels are never used for photometry. Residual contrast includes
    solar structure and is not a calibrated photon-noise significance.
    """
    raw = np.asarray(image, dtype=float)
    if raw.ndim != 2 or min(raw.shape) < 3:
        raise ValueError('Supply a [y,x] image with both dimensions at least three.')
    config.validate()
    valid = np.isfinite(raw)
    if valid_mask is None and not valid.all():
        raise ValueError('Non-finite image: provide an explicit valid_mask.')
    if valid_mask is not None:
        supplied = np.asarray(valid_mask)
        if supplied.shape != raw.shape or supplied.dtype != bool:
            raise ValueError('valid_mask must be boolean and match the image shape.')
        valid &= supplied
    if not valid.any():
        zero = np.zeros_like(raw)
        return FilteredFrame(zero, zero.copy(), zero.copy(), zero.copy(), zero.copy(), valid, 1.)
    weighted = np.where(valid, raw, 0.)

    def smooth(operator, scale):
        if valid.all():
            return operator(raw, scale)
        weight = operator(valid.astype(float), scale)
        return np.divide(operator(weighted, scale), weight, out=np.zeros_like(raw), where=weight > 1e-12)

    c = config
    smoothed = smooth(ndi.gaussian_filter, c.noise_sigma)
    background = (smooth(ndi.gaussian_filter, c.background_sigma) if c.background_kind == 'gaussian'
                  else smooth(ndi.uniform_filter, c.background_width))
    residual = smoothed - background
    # Bound the local contrast scale below by the frame's high-frequency noise.
    # Strong residual structure increases the denominator near bright backgrounds.
    floor = np.finfo(float).eps * max(1., np.abs(raw[valid]).max())
    noise = max(mad((raw - smooth(ndi.gaussian_filter, .7))[valid]), floor)
    scale = np.maximum(noise, .35 * np.sqrt(ndi.gaussian_filter(residual**2, c.background_sigma)))
    marker = residual if c.marker_sigma is None else smooth(ndi.gaussian_filter, c.marker_sigma) - background
    return FilteredFrame(smoothed, background, residual, marker, residual / scale, valid, noise)
