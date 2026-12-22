# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods under test: Jafarzadeh et al. (2013), A&A, 549, A116; doi:10.1051/0004-6361/201220089.
# Crocker & Grier (1996), J. Colloid Interface Sci., 179, 298–310; doi:10.1006/jcis.1996.0217.

"""Cross-check catalogue measurements against the original pixels and the binary mask."""
import numpy as np
import pandas as pd
import pytest
from skimage.measure import regionprops
from WaLSAlib import BrightPoints as bp


@pytest.mark.parametrize("sigma_y", [1.8, 3.2])
def test_mask_measurements_and_export(sigma_y, tmp_path):
    y, x = np.indices((96, 96))
    images = np.array([
        5 + 6 * np.exp(-0.5 * (((x - 44 - t) / 1.8)**2 + ((y - 48) / sigma_y)**2))
        for t in range(4)
    ])
    result = bp.analyse(images, origin=(18, 30), times_s=[0, 3, 6, 9], pixel_size_km=(12, 14))
    assert len(result.tracks) == len(images)
    for row in result.tracks.itertuples():
        mask = result.label_image(row.frame) == row.detection_id + 1
        values = images[row.frame][mask]
        region = regionprops(mask.astype(int), intensity_image=images[row.frame])[0]
        np.testing.assert_allclose(
            [row.min_I, row.median_I, row.mean_I, row.peak_I, row.sum_I],
            [values.min(), np.median(values), values.mean(), values.max(), values.sum()],
        )
        cy, cx = region.centroid_weighted
        np.testing.assert_allclose([row.raw_cog_x_px, row.raw_cog_y_px], [cx + 18, cy + 30])
        assert row.eccentricity == pytest.approx(region.eccentricity, abs=1e-8)
        assert row.area_px2 == mask.sum()
        assert row.area_km2 == mask.sum() * 12 * 14
    bp.save_result(result, tmp_path)
    restored = bp.load_result(tmp_path)
    pd.testing.assert_frame_equal(restored.tracks, result.tracks, check_dtype=False, check_exact=False)


def test_signed_intensity_keeps_photometry():
    y, x = np.indices((96, 96))
    image = -9 + 2 * np.exp(-((x - 48)**2 + (y - 47)**2) / 8)
    rows, masks, _ = bp.detect_frame(image)
    assert len(rows) == 1
    row = rows[0]
    assert np.isnan(row["raw_cog_x_px"]) and np.isnan(row["raw_cog_y_px"])
    assert row["peak_I"] == image.ravel()[masks[0]].max()
    assert row["mean_I"] < 0 and np.isfinite(row["x_px"])


def test_local_core_handles_invalid_support_and_signed_background():
    y, x = np.indices((81, 81))
    source = 3 * np.exp(-((x-40)**2 + (y-40)**2) / 8)
    image = -8 + 0.01*x - 0.002*y + source
    valid = np.ones_like(image, dtype=bool)
    valid[40, 48] = False
    image[~valid] = np.nan
    config = bp.DetectionConfig(local_background_radius=12)
    rows, masks, _ = bp.detect_frame(image, config, valid)
    row = min(rows, key=lambda r: np.hypot(r["x_px"]-40, r["y_px"]-40))
    pixels = masks[rows.index(row)]
    assert np.all(valid.ravel()[pixels])
    assert np.hypot(row["x_px"]-40, row["y_px"]-40) < 0.5
    assert row["mean_I"] == pytest.approx(image.ravel()[pixels].mean())
    for bad in (True, 4, 9.5):
        with pytest.raises(ValueError, match="local_background_radius"):
            bp.DetectionConfig(local_background_radius=bad).validate()
