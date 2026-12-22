# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0

"""Input contracts shared by image, tracking and measurement interfaces."""
import numpy as np


def timestamps(times_s, count):
    """Return increasing exposure times, or the frame index when times are absent."""
    times = np.arange(count, dtype=float) if times_s is None else np.asarray(times_s, float)
    if times.shape != (count,) or not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
        raise ValueError('times_s must contain one finite, strictly increasing time per frame.')
    return times


def detection_table(table):
    """Validate frame indices, distinct detection IDs and positive core measurements."""
    required = ('frame', 'detection_id', 'x_px', 'y_px', 'area_px2', 'residual_peak', 'usable')
    if any(k not in table for k in required):
        raise ValueError(f'Detection table requires {required}.')
    if table.empty:
        return
    for k in required[:-1]:
        if not np.isfinite(table[k].to_numpy(dtype=float)).all():
            raise ValueError(f'{k} must be finite.')
    for k in ('frame', 'detection_id'):
        if (table[k] < 0).any() or (table[k] % 1 != 0).any():
            raise ValueError(f'{k} must contain non-negative integers.')
    if table.detection_id.duplicated().any():
        raise ValueError('detection_id must be unique across the sequence.')
    if (table.area_px2 <= 0).any() or (table.residual_peak <= 0).any():
        raise ValueError('Measured areas and residual peaks must be positive.')
    if not table.usable.isin([True, False]).all():
        raise ValueError('usable must contain booleans.')
