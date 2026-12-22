# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0

"""Regression checks for temporal deblending, photometry and endpoint assignment."""
import numpy as np
import pytest

from WaLSAlib import BrightPoints as bp
from WaLSAlib.brightpoints.linking import assign, _endpoint_assignment
from WaLSAlib.brightpoints import temporal
from WaLSAlib.brightpoints.temporal import _choice


def sequence(case, seed=4):
    """Move a spot one pixel per exposure and vary only the central exposure."""
    y, x = np.indices((121, 121))
    rng = np.random.default_rng(seed)
    images = []
    for t in range(7):
        centre = 60+t-3
        sigma = 5.7 if case == 'expansion' and t == 3 else 3.
        frame = 1.+rng.normal(0., .02, x.shape)
        frame += np.exp(-((x-centre)**2+(y-60)**2)/(2*sigma**2))
        if case == 'encounter' and t == 3:
            frame += .85*np.exp(-((x-centre-10)**2+(y-60)**2)/18)
        images.append(frame)
    return np.asarray(images)


def analyse(cube, enabled=True):
    config = bp.DetectionConfig(noise_sigma=3., background_kind='boxcar', background_width=27)
    return bp.analyse(cube, config, temporal_refinement=enabled, origin=(300, 450),
                      times_s=np.arange(7)*30., pixel_size_km=14.5)


def target(result):
    rows = result.tracks.query('frame == 3 and abs(x_px-360) < 7 and abs(y_px-510) < 7')
    assert len(rows) == 1
    return rows.iloc[0]


def test_encounter_remeasures_one_observed_lobe():
    cube = sequence('encounter')
    original = cube.copy()
    old = analyse(cube, False)
    result = analyse(cube)
    a, b = target(old), target(result)
    assert b.temporal_status == 'split' and b.deblended
    assert abs(b.x_px-360) < abs(a.x_px-360)
    pixels = result.masks[b.detection_id]
    assert np.isin(pixels, old.masks[a.detection_id]).all()
    assert 60*121+60 in pixels and 60*121+70 not in pixels
    assert len(pixels) == b.area_px2 < a.area_px2
    assert b.area_km2 == len(pixels)*14.5**2
    y, x = np.divmod(pixels, 121)
    raw = cube[3, y, x]
    np.testing.assert_allclose([b.mean_I, b.median_I, b.min_I, b.peak_I, b.sum_I],
                               [raw.mean(), np.median(raw), raw.min(), raw.max(), raw.sum()])
    np.testing.assert_allclose([b.raw_cog_x_px, b.raw_cog_y_px],
                               np.average([x+300, y+450], axis=1, weights=raw))
    np.testing.assert_array_equal(original, cube)
    assert not result.tracks.duplicated(['track_id','frame']).any()
    assert not result.tracks.detection_id.duplicated().any()


@pytest.mark.parametrize('case', ['steady', 'expansion'])
def test_unimodal_changes_are_preserved(case):
    cube = sequence(case)
    old, new = analyse(cube, False), analyse(cube)
    assert len(old.masks) == len(new.masks)
    for a, b in zip(old.masks, new.masks):
        np.testing.assert_array_equal(a, b)
    assert target(old).area_px2 == target(new).area_px2


@pytest.mark.parametrize('shape', ['image', 'one-frame cube', 'two-frame cube'])
def test_analysis_without_two_temporal_neighbours(shape, monkeypatch):
    frames = sequence('encounter')[2:4]
    data = {'image': frames[1], 'one-frame cube': frames[1:], 'two-frame cube': frames}[shape]
    valid = np.ones(frames.shape[1:], dtype=bool)
    valid[0, 0] = False
    config = bp.DetectionConfig(noise_sigma=3., background_kind='boxcar', background_width=27)
    n_frames = 2 if shape == 'two-frame cube' else 1

    def unexpected_refinement(*args, **kwargs):
        pytest.fail('A sequence shorter than three frames reached temporal refinement')

    monkeypatch.setattr(temporal, 'refine_and_link', unexpected_refinement)
    result = bp.analyse(data, config, times_s=np.arange(n_frames)*30.,
                        pixel_size_km=14.5, valid_mask=valid)
    _, masks, _ = bp.detect_frame(frames[1], config, valid)
    assert masks
    labels = result.label_image(n_frames-1)
    expected = np.zeros(labels.size, dtype=bool)
    expected[np.concatenate(masks)] = True
    np.testing.assert_array_equal(labels != 0, expected.reshape(labels.shape))
    assert result.shape == (n_frames, *frames.shape[1:])
    assert not result.tracks.empty
    np.testing.assert_allclose(result.tracks.area_km2, result.tracks.area_px2 * 14.5**2)
    if n_frames == 1:
        assert result.tracks.speed_km_s.isna().all()
    assert result.provenance['temporal_refinement'] is False
    assert 'temporal_status' not in result.detections.columns
    assert 'temporal_status' not in result.tracks.columns


def test_neighbour_tie_and_irregular_exposure_times():
    parts = [(np.array([2., 0.]),), (np.array([6., 0.]),)]
    left, right = np.zeros(2), np.array([8., 0.])
    assert _choice(parts, left, right, .5, (8., 8.), .8) is None
    assert _choice(parts, left, right, .25, (3., 9.), .8) == 0
    assert _choice(parts, left, right, .75, (9., 3.), .8) == 1


def test_missing_frame_remains_empty():
    data = sequence('encounter')
    mask = np.ones_like(data, bool)
    mask[2] = False
    result = bp.analyse(data, bp.DetectionConfig(noise_sigma=3.), valid_mask=mask)
    assert not result.label_image(2).any()
    assert not (result.detections.query('frame == 3').temporal_status == 'split').any()


def test_sparse_endpoint_costs_match_dense_assignment():
    rng = np.random.default_rng(128)
    for _ in range(10):
        costs = rng.uniform(0., 4., (140, 140))
        costs[rng.random(costs.shape) > .015] = np.inf
        edges = {(i, j):costs[i, j] for i, j in zip(*np.where(np.isfinite(costs)))}
        assert _endpoint_assignment(edges, 3., .2) == assign(costs, 3., .2)
