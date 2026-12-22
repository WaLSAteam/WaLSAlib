# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods under test: Duckenfield et al. (2027, in prep.).
# Kittler & Illingworth (1986); doi:10.1016/0031-3203(86)90030-0.
# Otsu (1979); doi:10.1109/TSMC.1979.4310076.

"""Scientific invariants and independent references for the ConvexHull module."""

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from WaLSAlib import convex_hull, linefit
from WaLSAlib.WaLSA_ConvexHull import (
    BoundaryError, ThresholdError, boundaries_from_idl, boundaries_to_idl,
    binsize_fd, convex_boundary_radial, curvelength, densify_boundary,
    extract_boundary, frequency_shifts, get_bdry_parameters, get_convex_hull,
    minimum_error_threshold, modal_assurance_criterion, otsu_threshold,
    polygon_area, polygon_centroid, polygon_mask, resample_boundary,
    threshold_intensity,
)


SQUARE = np.array([[0., 0.], [2., 0.], [2., 2.], [0., 2.]])
L_SHAPE = np.array([[0., 0.], [3., 0.], [3., 1.], [1., 1.], [1., 3.], [0., 3.]])


def pore_image(dx=0, bright=False):
    # Asymmetric, non-square image catches x/y transposition and mask shifts.
    image = np.full((23, 37), 10.)
    image[6:15, 10 + dx:23 + dx] = 2.
    return 12 - image if bright else image


def test_top_level_api_is_callable():
    assert callable(convex_hull) and callable(linefit)


def test_met_matches_direct_criterion():
    rng = np.random.default_rng(420)
    data = np.r_[rng.normal(20, 4, 2100), rng.normal(60, 9, 9000)]
    result = threshold_intensity(data, bin_width=1.25)
    p = result.counts / result.counts.sum()
    c = result.centres
    reference = np.full(len(p) - 1, np.nan)
    for t in range(1, len(p) - 1):  # check every admissible histogram split
        lo, hi = p[:t + 1], p[t + 1:]
        p1, p2 = lo.sum(), hi.sum()
        if p1 <= 0 or p2 <= 0:
            continue
        m1, m2 = (lo * c[:t + 1]).sum() / p1, (hi * c[t + 1:]).sum() / p2
        v1 = (lo * (c[:t + 1] - m1)**2).sum() / p1
        v2 = (hi * (c[t + 1:] - m2)**2).sum() / p2
        if np.count_nonzero(lo) >= 2 and np.count_nonzero(hi) >= 2:
            reference[t] = 1 + p1 * np.log(v1) + p2 * np.log(v2) - 2 * (p1 * np.log(p1) + p2 * np.log(p2))
    assert_allclose(result.criterion, reference, atol=2e-12, equal_nan=True)
    assert result.threshold == c[np.nanargmin(reference)]
    assert minimum_error_threshold(data, bin_width=1.25) == result.threshold


def test_histogram_grid_and_otsu_tie_convention():
    result = threshold_intensity([0., 1., 2., 3., 4.], method="otsu", bin_width=1.)
    assert_array_equal(result.edges, np.arange(6))
    assert_array_equal(result.counts, np.ones(5))
    assert_allclose(otsu_threshold([0., 0., 4., 4.], bin_width=1.), 2.)
    edge = threshold_intensity([0., 0., 4., 4.], method="otsu", bin_width=1., location="edge")
    assert edge.threshold == 2.5


def test_fd_and_threshold_affine_equivariance():
    rng = np.random.default_rng(17)
    values = np.r_[rng.normal(1, .2, 1200), rng.normal(5, .4, 4000)]
    assert_allclose(binsize_fd(values), 2 * np.subtract(*np.percentile(values, [75, 25])) / np.cbrt(len(values)))
    a = minimum_error_threshold(values, bins=64)
    b = minimum_error_threshold(values * 3 + 200, bins=64)
    assert_allclose(b, a * 3 + 200)
    assert_allclose(minimum_error_threshold(np.r_[values, np.nan, np.inf], bins=64), a)


@pytest.mark.parametrize("data", [[1, 1, 1], [np.nan, np.inf], [0, 0, 1, 1]])
def test_invalid_met_fails_without_silent_fallback(data):
    with pytest.raises(ThresholdError):
        minimum_error_threshold(data, bins=8)


def test_histogram_validation_and_mask():
    with pytest.raises(ThresholdError, match="zero"):
        binsize_fd([0] * 100 + [1])
    with pytest.raises(ValueError, match="enclose"):
        threshold_intensity([0, 1, 2, 3], bins=[.5, 1.5, 2.5])
    with pytest.raises(ValueError, match="not both"):
        threshold_intensity([0, 1, 2, 3], bins=10, bin_width=1)
    a = threshold_intensity([0, 1, 9, 10, 1000], method="otsu", bins=10, mask=[1, 1, 1, 1, 0])
    b = threshold_intensity([0, 1, 9, 10], method="otsu", bins=10)
    assert a.threshold == b.threshold


def test_analytic_geometry_and_translation():
    for p in [SQUARE, SQUARE[::-1], np.vstack((SQUARE, SQUARE[0]))]:
        assert polygon_area(p) == 4
        assert curvelength(p) == 8
        assert_allclose(polygon_centroid(p), [1, 1])
    assert curvelength(SQUARE, closed=False) == 6
    assert curvelength(np.vstack((SQUARE, SQUARE[0])), closed=False) == 8
    assert polygon_area(SQUARE + 1e9) == 4
    assert_allclose(polygon_centroid(SQUARE + 1e9), [1e9 + 1, 1e9 + 1])


def test_concavity_hull_and_shape_metrics():
    h = get_convex_hull(L_SHAPE)
    assert polygon_area(L_SHAPE) == 5
    assert polygon_area(h) == 7
    assert len(h) == 5
    assert_allclose(curvelength(h), 8 + np.sqrt(8))
    assert all(any(np.array_equal(vertex, p) for p in L_SHAPE) for vertex in h)
    m = get_bdry_parameters(L_SHAPE)
    assert_allclose(m["solidity"], 5 / 7)
    assert_allclose(m["convexity_deficiency"], -.4)
    assert_allclose(m["roughness"]**2 * m["circularity"], 1)
    assert_allclose(m["circularity_ratio"], m["circularity"] / m["hull_circularity"])
    scaled = get_bdry_parameters(L_SHAPE, spacing=(.12, .12))
    assert_allclose(scaled["area"], 5 * .12**2)
    assert_allclose(scaled["perimeter"], 12 * .12)
    assert_allclose(scaled["solidity"], m["solidity"])
    assert_allclose(get_bdry_parameters(SQUARE, spacing=(2, 1))["area"], 8)


def test_mask_includes_edges_without_pixel_shift():
    p = SQUARE + [7, 3]
    mask = polygon_mask(p, (12, 19))
    expected = np.zeros((12, 19), bool)
    expected[3:6, 7:10] = True
    assert_array_equal(mask, expected)
    assert_array_equal(polygon_mask(p[::-1], mask.shape), expected)
    assert not polygon_mask(p + 100, mask.shape).any()
    assert polygon_mask(L_SHAPE, (4, 4)).sum() == 12


@pytest.mark.parametrize("points", [[[1, 1], [2, 2]], [[0, 0], [1, 1], [2, 2]], [[0, 0], [1, 0], [np.nan, 1]]])
def test_degenerate_hull_rejected(points):
    with pytest.raises(BoundaryError):
        get_convex_hull(points)


def test_longest_segment_densification_preserves_vertices_and_closure():
    result = densify_boundary(SQUARE, 6)
    assert_array_equal(result, [[0, 0], [1, 0], [2, 0], [2, 2], [0, 2], [0, 0]])
    assert polygon_area(result) == 4
    assert curvelength(result) == 8
    with pytest.raises(ValueError, match="discard"):
        densify_boundary(SQUARE, 4)


def test_arc_length_sampling_and_endpoint():
    p = resample_boundary(SQUARE, 8)
    assert_allclose(p, [[0, 0], [1, 0], [2, 0], [2, 1], [2, 2], [1, 2], [0, 2], [0, 1]])
    loop = resample_boundary(SQUARE, 9, endpoint=True)
    assert_allclose(loop[:-1], p)
    assert_array_equal(loop[-1], loop[0])
    assert not np.array_equal(p[0], p[-1])


def test_exact_radial_intersections_on_rectangle():
    p, r, theta = convex_boundary_radial(SQUARE, [1, 1], 65, endpoint=True, return_polar=True)
    expected = 1 / np.maximum(abs(np.cos(theta)), abs(np.sin(theta)))
    assert_allclose(r, expected)
    assert_allclose(np.max(np.abs(p - 1), axis=1), 1)
    assert_array_equal(p[0], p[-1])
    with pytest.raises(BoundaryError, match="strictly inside"):
        convex_boundary_radial(SQUARE, [0, 0])
    with pytest.raises(BoundaryError, match="convex"):
        convex_boundary_radial(L_SHAPE)


def test_linear_polar_is_distinct_from_exact_and_has_periodic_seam():
    linear, radius, theta = convex_boundary_radial(SQUARE, [1, 1], 20, method="linear", endpoint=True, return_polar=True)
    assert_allclose(radius, np.sqrt(2))  # equal corner radii interpolate to a circle
    exact = convex_boundary_radial(SQUARE, [1, 1], 20, endpoint=True)
    assert np.max(np.abs(linear - exact)) > .3
    assert_array_equal(linear[0], linear[-1])
    assert theta[-1] == 2 * np.pi


def test_moving_origin_removes_translation_while_fixed_origin_retains_it():
    translation = np.array([.25, -.15])
    origin = np.array([1., 1.])
    _, original_r, _ = convex_boundary_radial(SQUARE, origin, return_polar=True)
    shifted = SQUARE + translation
    _, centred_r, _ = convex_boundary_radial(shifted, origin + translation, return_polar=True)
    _, fixed_r, _ = convex_boundary_radial(shifted, origin, return_polar=True)
    assert_allclose(centred_r, original_r, atol=1e-14)
    assert np.max(np.abs(fixed_r - original_r)) > .2


def test_radial_sampling_against_literal_reference():
    hull = get_convex_hull([[0, 0], [5, 0], [4, 3], [1, 4]])
    dense = densify_boundary(hull, 100)
    centre = np.array([2.2, 1.3])
    relative = dense - centre
    angles = np.mod(np.arctan2(relative[:, 1], relative[:, 0]), 2 * np.pi)
    radius = np.sqrt(np.sum(relative**2, axis=1))
    idx = np.argsort(angles, kind="stable")
    angles, radius = angles[idx], radius[idx]
    grid = np.linspace(0, 2 * np.pi, 180)
    expected_r = np.interp(grid, np.r_[angles[-1] - 2*np.pi, angles, angles[1] + 2*np.pi],
                           np.r_[radius[-1], radius, radius[1]])
    expected = centre + expected_r[:, None] * np.column_stack((np.cos(grid), np.sin(grid)))
    actual = convex_boundary_radial(dense, centre, 180, method="linear", endpoint=True, legacy_padding=True)
    assert_allclose(actual, expected, atol=1e-14)


@pytest.mark.parametrize("bright", [False, True])
@pytest.mark.parametrize("contour", ["intensity", "binary"])
def test_extraction_orientation_mask_and_centroid(bright, contour):
    image = pore_image(bright=bright)
    result = extract_boundary(image, threshold=6, foreground="bright" if bright else "dark", contour=contour)
    expected = np.zeros(image.shape, bool)
    expected[6:15, 10:23] = True
    assert_array_equal(result.mask, expected)
    assert_allclose(result.centroid, [16, 10])
    assert_allclose(result.boundary.min(axis=0), [9.5, 5.5])
    assert_allclose(result.boundary.max(axis=0), [22.5, 14.5])
    # Linear interpolation bevels each corner by half a square pixel in total.
    assert_allclose(polygon_area(result.boundary), 13 * 9 - .5)


def test_contour_intensity_uses_original_level_not_binary_level():
    result = extract_boundary(pore_image(), threshold=4)
    assert_allclose(result.boundary.min(axis=0), [9.75, 5.75])
    assert_allclose(result.boundary.max(axis=0), [22.25, 14.25])


def test_seed_selection_and_pixel_weighted_centroid():
    image = pore_image()
    image[2:5, 2:5] = 1
    result = extract_boundary(image, threshold=6, seed=(3, 3))
    assert_allclose(result.centroid, [3, 3])
    assert result.mask.sum() == 9
    image[6:15, 10:23] = np.arange(13)[None, :] / 10 + 1
    result = extract_boundary(image, threshold=6, seed=(15, 10))
    yy, xx = np.nonzero(result.mask)
    assert_allclose(result.centroid, [np.average(xx, weights=image[result.mask]), np.average(yy, weights=image[result.mask])])


def test_open_boundary_and_invalid_interior_fail():
    image = pore_image()
    image[:15, 10:23] = 2  # touch image edge
    with pytest.raises(BoundaryError, match="open"):
        extract_boundary(image, threshold=6)
    image = pore_image()
    image[10, 16] = np.nan
    with pytest.raises(BoundaryError, match="invalid"):
        extract_boundary(image, threshold=6)


def test_intensity_islands_are_filled_and_reported():
    image = pore_image()
    image[9:12, 15:18] = 10
    result = extract_boundary(image, threshold=6)
    assert result.mask[10, 16]
    assert "9 pixels" in result.diagnostics[0]
    assert result.candidate_count == 1


def test_negative_intensity_requires_explicit_centroid_choice():
    with pytest.raises(BoundaryError, match="nonnegative"):
        extract_boundary(pore_image() - 5, threshold=1)
    result = extract_boundary(pore_image() - 5, threshold=1, centroid="geometric")
    assert_allclose(result.centroid, [16, 10])


def test_cube_tracking_and_explicit_axis():
    cube = np.stack([pore_image(), pore_image(1), pore_image(2)])
    # A distractor grows larger in later frames, but has no overlap with target.
    cube[1:, 1:22, 0:8] = 2
    result = convex_hull(cube, threshold=6, seed=(16, 10), sampling="radial")
    assert_allclose(result.centroids, [[16, 10], [17, 10], [18, 10]])
    swapped = convex_hull(cube.transpose(1, 2, 0), time_axis=2, threshold=[6, 6, 6], seed=(16, 10), sampling="radial")
    assert_allclose(swapped.samples, result.samples)
    assert result.samples.shape == (3, 180, 2)
    for frame in result.frames:
        assert not np.any(frame.original.mask & ~frame.hull_mask)


def test_record_failed_frames_and_npz_roundtrip(tmp_path):
    cube = np.stack([pore_image(), np.full((23, 37), np.nan), pore_image(1)])
    result = convex_hull(cube, threshold=6, errors="record")
    assert_array_equal(result.valid, [True, False, True])
    assert np.isnan(result.samples[1]).all()
    assert result.messages[1]
    filename = tmp_path / "result.npz"
    result.save(filename)
    with np.load(filename, allow_pickle=False) as archive:
        assert_array_equal(archive["valid"], result.valid)
        assert_allclose(archive["samples"], result.samples, equal_nan=True)
        assert archive["metrics"].shape == (3, 14)
        assert "numpy_version" in archive["settings_json"].item()
        back = boundaries_from_idl(archive["boundaries_idl"], archive["boundary_counts"])
        assert_allclose(back[0], result.frames[0].original.boundary)
        assert back[1].shape == (0, 2)


def test_track_no_overlap_is_failure_not_jump():
    first = np.full((30, 60), 10.)
    first[5:12, 5:12] = 2
    second = np.full_like(first, 10.)
    second[15:25, 35:50] = 2
    result = convex_hull([first, second], threshold=6, errors="record")
    assert_array_equal(result.valid, [True, False])
    assert "no overlap" in result.messages[1]


def test_global_otsu_threshold_is_shared():
    cube = np.stack([pore_image(), pore_image() + 1])
    result = convex_hull(cube, threshold_scope="global", method="otsu", bins=32)
    expected = otsu_threshold(cube, bins=32)
    assert_allclose(result.thresholds, expected)
    assert result.frames[0].original.threshold_result is result.frames[1].original.threshold_result


def test_met_segmentation_recovers_known_noisy_feature():
    rng = np.random.default_rng(25)
    y, x = np.mgrid[:81, :119]
    truth = ((x - 59) / 21)**2 + ((y - 40) / 17)**2 < 1
    image = np.where(truth, rng.normal(2, .12, truth.shape), rng.normal(8, .3, truth.shape))
    result = convex_hull(image, seed=(59, 40))
    mask = result.frames[0].original.mask
    assert (mask & truth).sum() / (mask | truth).sum() > .99
    assert_allclose(result.centroids[0], [59, 40], atol=.1)


def test_roi_and_binary_input_workflow():
    image = pore_image()
    image[2:5, 2:5] = 1
    roi = np.zeros(image.shape, bool)
    roi[4:18, 8:26] = True
    result = extract_boundary(image, threshold=6, roi=roi)
    assert_allclose(result.centroid, [16, 10])
    binary = image < 6
    result = convex_hull(binary, threshold=.5, foreground="bright", centroid="binary")
    assert_allclose(result.centroids[0], [16, 10])


def test_all_failed_frames_export_without_pickle(tmp_path):
    result = convex_hull(np.ones((2, 8, 9)), errors="record")
    assert not result.valid.any()
    result.save(tmp_path / "failed.npz")
    with np.load(tmp_path / "failed.npz", allow_pickle=False) as archive:
        assert archive["metrics"].shape == (2, 0)
        assert archive["boundaries_idl"].shape == (2, 2, 0)


def test_radial_geometry_pipeline():
    result = convex_hull(pore_image(), threshold=6, sampling="idl_radial", endpoint=True, metrics_geometry="idl_radial")
    frame = result.frames[0]
    expected = convex_boundary_radial(densify_boundary(frame.hull, 100), frame.original.centroid,
                                      180, method="linear", endpoint=True, legacy_padding=True)
    assert_allclose(frame.sampled_boundary, expected)
    assert_allclose(frame.metrics["hull_area"], polygon_area(expected))


def test_padded_boundary_layout_rejects_internal_padding():
    source = [SQUARE, np.vstack((L_SHAPE, L_SHAPE[0]))]
    padded = boundaries_to_idl(source)
    back = boundaries_from_idl(padded)
    for a, b in zip(source, back):
        assert_array_equal(a, b)
    padded[:, 0, 1] = np.nan
    with pytest.raises(ValueError, match="padding"):
        boundaries_from_idl(padded)


def test_mac_complex_scaling_unequal_mode_counts_and_weights():
    modes = np.eye(4).reshape(2, 2, 4)
    other = modes[..., [1, 0, 2]] * np.array([2j, -3, 1e100])
    mac = modal_assurance_criterion(modes, other, weights=[[1, 2], [3, 4]])
    assert_allclose(mac, np.eye(4)[:, [1, 0, 2]])
    assert_allclose(modal_assurance_criterion(modes.transpose(2, 0, 1), other.transpose(2, 0, 1), mode_axis=0), mac)


def test_mac_common_domain_nan_handling_and_zero_norm():
    u = np.array([[1., 2.], [2., 1.], [3., 4.], [5., 6.]])
    v = u.copy()
    v[0, 0] = np.nan
    with pytest.raises(ValueError, match="Nonfinite"):
        modal_assurance_criterion(u, v)
    actual = modal_assurance_criterion(u, v, nan_policy="omit")
    assert_allclose(actual, modal_assurance_criterion(u[1:], u[1:]))
    assert_allclose(actual, modal_assurance_criterion(u, v, mask=[0, 1, 1, 1]))
    with pytest.raises(ValueError, match="zero-norm"):
        modal_assurance_criterion(u, np.zeros_like(u))
    with pytest.raises(ValueError, match="Empty"):
        modal_assurance_criterion(u, u, mask=np.zeros(4, bool))


def test_frequency_shifts():
    assert_allclose(frequency_shifts([1, 2], [.9, 1.8]), [-10, -10])
    with pytest.raises(ValueError):
        frequency_shifts([0, 2], [1, 2])
