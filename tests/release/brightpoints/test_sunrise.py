# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods under test: Jafarzadeh et al. (2013), A&A, 549, A116; doi:10.1051/0004-6361/201220089.
# Crocker & Grier (1996), J. Colloid Interface Sci., 179, 298–310; doi:10.1006/jcis.1996.0217.

"""Reproduce the reviewed target footprints on the repository's eleven-frame excerpt."""
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits
from WaLSAlib import BrightPoints as bp


def test_sunrise_target_masks():
    examples = Path(__file__).resolve().parents[3] / "examples/BrightPoints"
    if not examples.is_dir():
        pytest.skip("The observational excerpt is supplied with the repository examples.")
    # Rounded geometric centres of the independently stored reference footprints
    # in the excerpt grid, in exposure order. Allow for a revised core perimeter.
    channels = (
        ("CONTINUUM", (502, 1254), 8,
         [(57, 63), (59, 59), (61, 58), (59, 59), (56, 58), (54, 57), (53, 55), (52, 54), (55, 52), (55, 49), (55, 47)]),
        ("LINE_CORE", (498, 1254), 8,
         [(55, 68), (55, 64), (55, 59), (58, 56), (55, 56), (53, 59), (51, 54), (49, 54), (51, 55), (51, 52), (53, 49)]),
        ("CA_II_H", (501, 1255), 10,
         [(53, 68), (54, 66), (57, 60), (59, 57), (56, 59), (54, 59), (51, 58), (51, 55), (50, 55), (52, 55), (52, 51)]),
    )
    anchor = None
    with fits.open(examples / "data/sunrise_i_frames32_42.fits.gz", checksum=True) as hdus:
        header = hdus[0].header
        assert (header["FRAME0"], header["FRAME1"]) == (32, 42)
        for channel, seed, offset, reference_centres in channels:
            cube = hdus[channel].data
            assert cube.shape == (11, 101, 101)
            config = bp.DetectionConfig()
            if channel == "LINE_CORE":
                config = bp.DetectionConfig(noise_sigma=1.6, marker_sigma=0.8, background_kind="boxcar")
            result = bp.analyse(cube, config, origin=(header["X0"], header["Y0"]),
                                times_s=np.arange(11) * header["CADENCE"], pixel_size_km=header["PIXSZKM"])
            if anchor is None:
                rows = result.tracks.query("frame == 7")
                distance = np.hypot(rows.x_px - seed[0], rows.y_px - seed[1])
                assert distance.min() <= 6
                anchor = result.tracks[result.tracks.track_id == rows.loc[distance.idxmin(), "track_id"]]
                target = anchor
            else:
                selected, _, _ = bp.select_counterpart(result.detections, anchor, 7, seed,
                                                       bp.AssociationConfig(max_offset_px=offset), result.events)
                target = selected.loc[~selected.shape_caution]
            target = target.sort_values("frame")
            np.testing.assert_array_equal(target.frame, np.arange(11))
            masks = [result.label_image(r.frame) == r.detection_id + 1 for r in target.itertuples()]
            for mask, (cx, cy) in zip(masks, reference_centres):
                y, x = np.where(mask)
                assert np.hypot(x.mean()-cx, y.mean()-cy) <= 3
                assert mask[round(cy), round(cx)]


def test_local_boundary_on_observed_bright_background():
    """Check recovery against the known source footprint, including a solar overlap."""
    examples = Path(__file__).resolve().parents[3] / "examples/BrightPoints"
    if not examples.is_dir():
        pytest.skip("The observational excerpt is supplied with the repository examples.")
    cube = fits.getdata(examples / "data/sunrise_i_frames32_42.fits.gz", extname="LINE_CORE").astype(float)
    y, x = np.indices(cube.shape[1:])
    config = bp.DetectionConfig(noise_sigma=1.6, marker_sigma=.8, background_kind="boxcar")
    for frame in (0, 5, 10):
        cx, cy = 41 + 2 * frame, 57
        core = np.exp(-((x-cx)**2 + (y-cy)**2) / (2 * 2.35**2))
        truth = core >= 0.6
        image = cube[frame] + 0.135 * core
        rows, masks, _ = bp.detect_frame(image, config)
        idx = np.argmin([np.hypot(r["x_px"]-cx, r["y_px"]-cy) for r in rows])
        measured = masks[idx]
        intersection = truth.ravel()[measured].sum()
        iou = intersection / (truth.sum() + len(measured) - intersection)
        assert iou > 0.7
        if frame == 5:  # Source frame 37.
            assert iou > 0.9
