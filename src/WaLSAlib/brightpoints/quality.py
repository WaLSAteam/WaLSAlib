# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods: Jafarzadeh et al. (2013), A&A, 549, A116; doi:10.1051/0004-6361/201220089.
# Crocker & Grier (1996), J. Colloid Interface Sci., 179, 298–310; doi:10.1006/jcis.1996.0217.

"""Optional temporal-support screening; original measurements remain intact."""
import numpy as np
import pandas as pd


def assess_tracks(tracks,min_samples=3,min_observed_span_s=None):
    """Return per-track support flags, without deleting short-lived candidates.

    Support is not magnetic validation. A min_samples cut rejects some real
    short-lived features as well as transient artefacts; report that selection.
    Review-only observations do not count towards strict temporal support.
    """
    if not isinstance(min_samples,(int,np.integer)) or min_samples<1:
        raise ValueError('min_samples must be a positive integer.')
    if min_observed_span_s is not None and (not np.isfinite(min_observed_span_s) or min_observed_span_s<0 or 'time_s' not in tracks):
        raise ValueError('A finite non-negative span requires physical time_s.')
    rows=[]
    for track,g in tracks.groupby('track_id'):
        strict=g.loc[~g.shape_caution] if 'shape_caution' in g else g
        span=float(strict.time_s.max()-strict.time_s.min()) if 'time_s' in strict and len(strict) else np.nan
        supported=len(strict)>=min_samples and (min_observed_span_s is None or span>=min_observed_span_s)
        rows.append(dict(track_id=track,samples=len(g),strict_samples=len(strict),observed_span_s=span,
                         supported=supported,reason='sufficient temporal support' if supported else 'short or insufficient strict observations'))
    return pd.DataFrame(rows,columns=['track_id','samples','strict_samples','observed_span_s','supported','reason'])
