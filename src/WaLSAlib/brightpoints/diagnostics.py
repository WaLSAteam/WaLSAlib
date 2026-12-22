# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods: Jafarzadeh et al. (2013), A&A, 549, A116; doi:10.1051/0004-6361/201220089.
# Crocker & Grier (1996), J. Colloid Interface Sci., 179, 298–310; doi:10.1006/jcis.1996.0217.

"""Sensitivity and cross-diagnostic timing checks without altering measurements."""
from dataclasses import replace
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from .detection import DetectionConfig,detect_frame
from .validation import timestamps


def boundary_sensitivity(image,seed_xy,config=DetectionConfig(),fractions=(.5,.6,.7),valid_mask=None):
    """Measure the same local peak at several core fractions.

    This is sensitivity to the boundary definition, not a statistical confidence
    interval. Missing/ambiguous matches stay missing. Coordinates are image-local.
    """
    rows=[]
    for fraction in fractions:
        d,masks,_=detect_frame(image,replace(config,core_fraction=fraction),valid_mask)
        near=[(r,k) for k,r in enumerate(d) if np.hypot(r['peak_x_px']-seed_xy[0],r['peak_y_px']-seed_xy[1])<=3]
        if len(near)!=1:
            rows.append(dict(core_fraction=fraction,area_px2=np.nan,x_px=np.nan,y_px=np.nan,status='missing or competing peaks'));continue
        r,_=near[0]
        rows.append(dict(core_fraction=fraction,area_px2=r['area_px2'],x_px=r['x_px'],y_px=r['y_px'],
                         status='usable' if r['usable'] else 'shape, edge or invalid-pixel review'))
    return pd.DataFrame(rows)


def match_times(reference_times_s,diagnostic_times_s,max_offset_s):
    """One-to-one exposure-time pairing; no temporal image interpolation.

    Times must use the same zero-point and convention (e.g. exposure midpoints).
    Returned unmatched reference exposures have NaN diagnostic frame/offset.
    Review registration and differing exposure durations separately.
    """
    a=timestamps(reference_times_s,len(reference_times_s));b=timestamps(diagnostic_times_s,len(diagnostic_times_s))
    if not np.isfinite(max_offset_s) or max_offset_s<0:raise ValueError('max_offset_s must be finite and non-negative.')
    distance=np.abs(a[:,None]-b[None,:])
    # Give each reference exposure an unmatched option. Its cost exceeds
    # the sum of all allowed offsets, favouring the greatest number of pairs.
    cost=np.c_[np.where(distance<=max_offset_s,distance,1e12),np.full((len(a),len(a)),(len(a)+1)*(max_offset_s+1))]
    ii,jj=linear_sum_assignment(cost);paired={i:j for i,j in zip(ii,jj) if j<len(b) and distance[i,j]<=max_offset_s}
    return pd.DataFrame([dict(reference_frame=i,diagnostic_frame=paired.get(i,np.nan),
        offset_s=b[paired[i]]-a[i] if i in paired else np.nan,status='matched' if i in paired else 'unmatched') for i in range(len(a))],
        columns=['reference_frame','diagnostic_frame','offset_s','status'])
