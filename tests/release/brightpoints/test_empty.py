# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods under test: Jafarzadeh et al. (2013), A&A, 549, A116; doi:10.1051/0004-6361/201220089.
# Crocker & Grier (1996), J. Colloid Interface Sci., 179, 298–310; doi:10.1006/jcis.1996.0217.

"""Empty calibrated sequences keep the physical table schema on export."""
import numpy as np
from pandas.api.types import is_float_dtype
from WaLSAlib import BrightPoints


def test_empty_calibrated_tracks(tmp_path):
    result = BrightPoints.analyse(np.ones((3, 80, 80)), times_s=[0, 4, 9], pixel_size_km=(12, 14))
    assert result.tracks.empty
    fields = ("time_s", "area_km2", "equivalent_diameter_km", "radius_gyration_km",
              "x_km", "y_km", "vx_km_s", "vy_km_s", "speed_km_s")
    assert all(is_float_dtype(result.tracks[name]) for name in fields)
    y, x = np.indices((80, 80))
    image = 1.0 + np.exp(-((x - 40)**2 + (y - 40)**2) / 8.0)
    populated = BrightPoints.analyse(np.stack([image] * 3), times_s=[0, 4, 9], pixel_size_km=(12, 14))
    assert len(populated.tracks) == 3
    assert list(result.tracks) == list(populated.tracks)
    assert result.provenance["software_version"] == BrightPoints.__version__
    BrightPoints.save_result(result, tmp_path)
    assert list(BrightPoints.load_result(tmp_path).tracks) == list(result.tracks)
