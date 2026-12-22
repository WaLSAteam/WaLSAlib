# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods under test: Duckenfield et al. (2027, in prep.).
# Otsu (1979); doi:10.1109/TSMC.1979.4310076.
# Chan & Vese (2001); doi:10.1109/83.902291.
# Márquez-Neila et al. (2014); doi:10.1109/TPAMI.2013.106.

"""Image-based scientific checks for segmentation, temporal support and export."""

from dataclasses import replace

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from WaLSAlib import ConvexHull as geometry, PoreBoundary as boundary


def image_and_config():
    y, x = np.indices((96, 116))
    # Two neighbouring cores joined by a weak dark bridge test identity, while
    # the asymmetric target catches transposition and artificial circularity.
    image = 1.+.001*x+.0005*y
    target = .78*np.exp(-((x-45)/11)**4-((y-48)/9)**4)
    neighbour = .75*np.exp(-((x-70)/7)**4-((y-48)/7)**4)
    image -= target+neighbour+.15*np.exp(-((x-58)/10)**2-((y-48)/2)**2)
    config = boundary.BoundaryConfig(
        core_boxes=((41, 49, 44, 52), (67, 73, 45, 51)),
        roi=(20, 92, 22, 76), min_area_px2=20., iterations=40,
    )
    return image, config


def test_original_contour_gain_invariance_and_neighbour_identity():
    image, config = image_and_config()
    original = boundary.segment(image, config)
    changed = boundary.segment(3.2*image+17, config)
    assert_array_equal(original.mask, changed.mask)
    assert_array_equal(original.boundary, changed.boundary)
    assert original.mask[48, 45] and not original.mask[48, 70]
    assert original.boundary.shape[1] == 2
    assert not np.array_equal(original.boundary[0], original.boundary[-1])
    assert original.metrics["solidity"] < 1
    assert_allclose(original.metrics["roughness"]**2*original.metrics["circularity"], 1)
    assert_allclose(original.metrics["eccentricity"], geometry.ellipse_eccentricity(original.boundary))


def test_ellipse_fit_recovers_known_axis_ratio_and_scaling():
    angle = np.linspace(0, 2*np.pi, 180, endpoint=False)
    ellipse = np.column_stack((6*np.cos(angle)+28, 4*np.sin(angle)+12))
    assert_allclose(geometry.ellipse_eccentricity(ellipse), np.sqrt(1-(4/6)**2), atol=1e-12)
    assert geometry.ellipse_eccentricity(ellipse, spacing=(1, 1.5)) < 1e-6


def test_local_background_removes_plane_and_gives_core_relative_contrast():
    y, x = np.indices((101, 111))
    plane = 6.+.003*x-.002*y
    image = plane-.6*np.exp(-((x-55)**2+(y-50)**2)/100)
    field, diagnostics = boundary.local_core_contrast(image, (55, 50))
    core = (x-55)**2+(y-50)**2 <= 16
    assert_allclose(np.median(field[core]), 0, atol=1e-10)
    assert_allclose(np.median(field[np.hypot(x-55, y-50) > 30]), 1, atol=2e-4)
    assert diagnostics["core_depth"] > 0
    config = boundary.BoundaryConfig(core_boxes=((52, 58, 47, 53),), contrast="local", iterations=40)
    result = boundary.segment(image, config)
    assert result.mask[50, 55] and not result.mask[50, 75]
    with pytest.raises(geometry.BoundaryError, match="annulus"):
        boundary.local_core_contrast(image, (5, 5))


def test_temporal_sequence_preserves_indices_and_one_pixel_update_envelope(tmp_path):
    image, config = image_and_config()
    cube = np.stack((image, image*1.3+4, image*.8-2))
    independent = boundary.segment_sequence(cube, config, temporal=False)
    result = boundary.segment_sequence(cube, config, cadence_s=2.11)
    assert result.valid.all() and result.registration_valid.all()
    assert_allclose(result.shifts_yx, 0, atol=.1)
    for current, measured in zip(result.frames, independent.frames):
        assert_array_equal(current.mask, measured.mask)
    assert_allclose(result.elapsed_s, [0, 2.11, 4.22])
    result.save(tmp_path/"boundaries.npz")
    with np.load(tmp_path/"boundaries.npz", allow_pickle=False) as archive:
        assert_array_equal(archive["valid"], True)
        assert archive["offsets"][-1] == len(archive["points"])
        assert archive["masks"].dtype == bool
    reordered = boundary.segment_sequence(np.moveaxis(cube, 0, 2), config, time_axis=2)
    assert_array_equal(result.frames[1].mask, reordered.frames[1].mask)


def test_failed_images_are_recorded_without_interpolation(tmp_path):
    image, config = image_and_config()
    cube = np.stack((image, np.ones_like(image), image))
    result = boundary.segment_sequence(cube, config, errors="record")
    assert_array_equal(result.valid, [True, False, True])
    assert result.frames[1] is None and "contrast" in result.messages[1]
    result.save(tmp_path/"gaps.npz")
    with np.load(tmp_path/"gaps.npz", allow_pickle=False) as archive:
        assert archive["offsets"][1] == archive["offsets"][2]
        assert not archive["masks"][1].any()
    with pytest.raises(geometry.BoundaryError, match="Frame 1"):
        boundary.segment_sequence(cube, config)


def test_configuration_rejects_ambiguous_boxes_and_odd_iteration_phase():
    image, config = image_and_config()
    with pytest.raises(ValueError, match="even"):
        replace(config, iterations=41)
    with pytest.raises(ValueError, match="overlap"):
        boundary.segment(image, replace(config, core_boxes=((41, 49, 44, 52),)*2))
    with pytest.raises(ValueError, match="strictly inside"):
        boundary.segment(image, replace(config, roi=(41, 90, 22, 76)))


def test_rotated_mode_pair_has_identical_space_without_identical_diagonal_mac():
    rng = np.random.default_rng(42)
    fields, _ = np.linalg.qr(rng.normal(size=(90, 3)))
    first = fields[:, :2]
    second = first @ np.array([[1., 1.], [-1., 1.]])/np.sqrt(2)
    assert_allclose(geometry.modal_assurance_criterion(first, second), .5)
    assert_allclose(geometry.eigenspace_agreement(first, second), 1, atol=1e-14)
    assert_allclose(geometry.eigenspace_agreement(first, fields[:, 1:]), [0, 1], atol=1e-14)
    with pytest.raises(ValueError, match="rank deficient"):
        geometry.eigenspace_agreement(np.repeat(first[:, :1], 2, axis=1), second)


def test_movie_uses_measured_sequence(tmp_path):
    from PIL import Image

    image, config = image_and_config()
    cube = np.stack((image, image*1.2))
    result = boundary.segment_sequence(cube, config, temporal=False)
    filename = boundary.boundary_movie(cube, result, tmp_path/"boundary.gif", dpi=40)
    with Image.open(filename) as movie:
        assert movie.n_frames == 2


def test_percentile_method_uses_frame_normalisation_and_published_defaults(monkeypatch):
    """The driving intensity uses percentile scaling and the 80/20 blend."""
    from scipy import ndimage as ndi
    from skimage import exposure
    import WaLSAlib.WaLSA_PoreBoundary as implementation

    image, config = image_and_config()
    config = replace(config, iterations=80)
    original = image.copy()
    recorded = {}
    evolve = implementation.segmentation.morphological_chan_vese

    def capture(field, num_iter, **kwargs):
        recorded.update(field=field.copy(), iterations=num_iter, **kwargs)
        return evolve(field, num_iter, **kwargs)

    monkeypatch.setattr(implementation.segmentation, 'morphological_chan_vese', capture)
    frame = boundary.segment(image, config)
    lower, upper = np.percentile(image, (1., 99.))
    normalised = np.clip((image-lower)/(upper-lower), 0, 1)
    expected = ndi.gaussian_filter(.8*normalised + .2*exposure.equalize_hist(normalised), .7)
    x0, x1, y0, y1 = config.roi
    assert_allclose(recorded['field'][::2, ::2], expected[y0:y1, x0:x1], atol=1e-14)
    assert recorded['field'].shape == ((y1-y0-1)*2+1, (x1-x0-1)*2+1)
    assert recorded['iterations'] == 80 and recorded['smoothing'] == 1
    assert recorded['lambda1'] == 2. and recorded['lambda2'] == 1.
    assert_allclose([frame.diagnostics['normalisation_lower'], frame.diagnostics['normalisation_upper']], [lower, upper])
    assert_array_equal(image, original)
    # The raw intensity threshold adapts to a different exposure.
    changed = boundary.segment(.4*image+7, config)
    assert_allclose(changed.diagnostics['threshold_raw'], .4*frame.diagnostics['threshold_raw']+7)
    assert_array_equal(frame.mask, changed.mask)


def test_local_method_follows_core_contrast_across_background_and_exposure_changes():
    """A fixed feature retains its contour as depth, plane and exposure vary."""
    y, x = np.indices((111, 131))
    profile = np.exp(-((x-55)**2+(y-55)**2)/100)
    config = boundary.BoundaryConfig(
        core_boxes=((52, 58, 52, 58),), contrast='local', min_area_px2=20.,
    )
    cases = [(1., .0001, -.00005, .5, 1., 0.),
             (2., -.0001, .0001, .06, 2.1, 4.),
             (3., .0001, -.0001, .2, .6, -1.)]
    frames, depths = [], []
    for base, gx, gy, depth, gain, offset in cases:
        image = gain*(base+gx*x+gy*y-depth*profile)+offset
        frames.append(boundary.segment(image, config))
        coordinate, diagnostics = boundary.local_core_contrast(image, (55, 55))
        assert_allclose(np.median(coordinate[np.hypot(x-55, y-55) <= 4]), 0, atol=1e-10)
        annulus = (np.hypot(x-55, y-55) >= 25) & (np.hypot(x-55, y-55) <= 35)
        assert_allclose(np.median(coordinate[annulus]), 1, atol=2e-4)
        depths.append(diagnostics['core_depth']/(gain*depth))
    for frame in frames:
        assert_array_equal(frame.mask, frames[0].mask)
        assert frame.mask[55, 55]
    assert_allclose(depths, depths[0], rtol=1e-6)


def test_local_thresholds_and_scales_are_adjustable_without_equalisation(monkeypatch):
    import WaLSAlib.WaLSA_PoreBoundary as implementation

    def unexpected_equalisation(*args, **kwargs):
        raise AssertionError('Local contrast must not use histogram equalisation.')

    monkeypatch.setattr(implementation.exposure, 'equalize_hist', unexpected_equalisation)
    y, x = np.indices((111, 131))
    image = 2+.001*x-.0005*y-.12*np.exp(-((x-55)/11)**4-((y-55)/9)**4)
    config = boundary.BoundaryConfig(
        core_boxes=((50, 60, 50, 60),), contrast='local',
        annulus_px=(18., 26.), core_radius_px=3., min_area_px2=20.,
    )
    areas = []
    for initial, support in [(.2, .3), (.35, .65)]:
        selected = replace(config, core_threshold=initial, core_support=support)
        frame = boundary.segment(image, selected)
        coordinate, _ = boundary.local_core_contrast(
            image, frame.seeds[0], annulus_px=selected.annulus_px,
            core_radius_px=selected.core_radius_px,
        )
        assert frame.diagnostics['threshold_normalised'] == initial
        assert np.all(coordinate[frame.mask] <= support)
        areas.append(frame.metrics['area'])
    assert areas[1] > 1.3*areas[0]


def test_registered_temporal_updates_remain_inside_native_pixel_envelope():
    from scipy import ndimage as ndi

    image, config = image_and_config()
    config = replace(config, core_boxes=((38, 54, 42, 56), (64, 78, 43, 56)),
                     roi=(20, 96, 22, 80), iterations=80)
    exposures = [(1., 0.), (.4, 3.), (2.3, -1.), (1.2, .5)]
    cube = np.stack([gain*ndi.shift(image, (.5*t, .6*t), order=1, mode='nearest')+offset
                     for t, (gain, offset) in enumerate(exposures)])
    independent = boundary.segment_sequence(cube, config, temporal=False)
    measured = boundary.segment_sequence(cube, config)
    assert measured.valid.all() and measured.registration_valid.all()
    assert_allclose(measured.shifts_yx, np.broadcast_to([.5, .6], (3, 2)), atol=.15)
    for original, updated in zip(independent.frames, measured.frames):
        mask, result = original.refined_mask, updated.refined_mask
        added, removed = result & ~mask, mask & ~result
        limit = config.temporal_band_px*config.upscale
        assert np.all(ndi.distance_transform_edt(~mask)[added] <= limit)
        assert np.all(ndi.distance_transform_edt(mask)[removed] <= limit)
        assert not np.any(result & ~original.allowed_region)
        target_x, target_y = updated.seeds[0]
        assert updated.mask[target_y, target_x]
        for neighbour_x, neighbour_y in updated.seeds[1:]:
            assert not updated.mask[neighbour_y, neighbour_x]



def test_radial_signal_intersects_edges_and_respects_physical_spacing():
    rectangle = np.array([[-2., -1.], [2., -1.], [2., 1.], [-2., 1.], [-2., -1.]])
    signal = boundary.radial_signal(rectangle, n_angles=9, endpoint=True, spacing=(1., 2.))
    assert signal.radii.shape == (1, 9)
    assert_allclose(signal.angles_rad, np.linspace(0, 2*np.pi, 9))
    assert_allclose(signal.radii[0], [2, 2*np.sqrt(2), 2, 2*np.sqrt(2), 2,
                                    2*np.sqrt(2), 2, 2*np.sqrt(2), 2])
    assert_allclose(signal.centres, [[0, 0]])
    assert_array_equal(signal.intersection_counts, 1)
    assert_array_equal(signal.valid, [True])
    assert signal.times_s is None


def test_radial_signal_keeps_measured_irregular_shape_and_periodic_angles():
    angles = np.linspace(0, 2*np.pi, 120, endpoint=False)
    radii = 3 + .8*np.cos(5*angles)
    points = radii[:, None]*np.column_stack((np.cos(angles), np.sin(angles)))
    grid = np.r_[angles, 2*np.pi, 2*np.pi+angles[1]]
    expected = np.r_[radii, radii[0], radii[1]]
    for method in ('exact', 'linear'):
        signal = boundary.radial_signal(points, centre=(0, 0), angles_rad=grid, method=method)
        assert_allclose(signal.radii[0], expected, atol=1e-12)
        assert_array_equal(signal.intersection_counts, 1)


def test_radial_signal_reference_centres_and_missing_frames():
    angles = np.linspace(0, 2*np.pi, 120, endpoint=False)
    circle = 3*np.column_stack((np.cos(angles), np.sin(angles)))
    frames = [circle+[-1., 0.], None, circle+[1., 0.]]
    fixed = boundary.radial_signal(frames, angles_rad=[0., np.pi], times_s=[0., 2., 5.])
    assert_allclose(fixed.radii[[0, 2]], [[2., 4.], [4., 2.]])
    assert_array_equal(fixed.valid, [True, False, True])
    assert_array_equal(fixed.times_s, [0., 2., 5.])
    assert np.isnan(fixed.radii[1]).all() and fixed.messages[1]
    moving = boundary.radial_signal(frames, centre='frame_centroid', angles_rad=[0., np.pi])
    assert_allclose(moving.radii[[0, 2]], 3.)
    assert_allclose(moving.centres[[0, 2]], [[-1., 0.], [1., 0.]], atol=1e-12)


def test_radial_signal_common_vertex_mean_uses_equalised_closed_polygons():
    square = np.array([[-2., -2.], [2., -2.], [2., 2.], [-2., 2.]])
    second = np.insert(square, 1, (0., -2.), axis=0) + [.25, .1]
    expected = np.mean([geometry.densify_boundary(p, 12, endpoint=True).mean(axis=0)
                        for p in (square, second)], axis=0)
    signal = boundary.radial_signal([square, second], centre='mean_vertices',
                                    densify_points=12, n_angles=24, method='linear')
    assert_allclose(signal.centres, np.tile(expected, (2, 1)))
    assert signal.valid.all()
    with pytest.raises(ValueError, match='densify_points'):
        boundary.radial_signal([square, second], densify_points=4)


def test_radial_signal_handles_multiple_ray_intersections_explicitly():
    polygon = np.array([[-3, -3], [3, -3], [3, -1], [-1, -1],
                        [-1, 1], [3, 1], [3, 3], [-3, 3]])
    options = dict(centre=(-2, 0), angles_rad=[np.arctan(.4)])
    with pytest.raises(geometry.BoundaryError, match='Multiple boundary intersections'):
        boundary.radial_signal(polygon, **options)
    inner = boundary.radial_signal(polygon, multiple='inner', **options)
    outer = boundary.radial_signal(polygon, multiple='outer', **options)
    assert_allclose(inner.radii, np.sqrt(1+.4**2))
    assert_allclose(outer.radii, 5*np.sqrt(1+.4**2))
    assert_array_equal(inner.intersection_counts, [[3]])
    assert_array_equal(outer.intersection_counts, [[3]])
    with pytest.raises(geometry.BoundaryError, match='single radius'):
        boundary.radial_signal(polygon, method='linear', **options)
    failed = boundary.radial_signal(polygon, errors='record', **options)
    assert not failed.valid[0] and np.isnan(failed.radii).all()
    assert 'Multiple boundary intersections' in failed.messages[0]


def test_radial_signal_accepts_measurements_and_validates_geometry():
    image, config = image_and_config()
    sequence = boundary.segment_sequence(np.stack([image, image]), config, cadence_s=2.11, temporal=False)
    signal = boundary.radial_signal(sequence, centre=sequence.frames[0].seeds[0], multiple='outer')
    assert signal.radii.shape == (2, 360) and signal.valid.all()
    assert_allclose(signal.times_s, sequence.elapsed_s)
    single = boundary.radial_signal(sequence.frames[0], centre=sequence.frames[0].seeds[0], multiple='outer')
    assert_allclose(single.radii[0], signal.radii[0])
    square = np.array([[0., 0.], [2., 0.], [2., 2.], [0., 2.]])
    with pytest.raises(geometry.BoundaryError, match='strictly inside'):
        boundary.radial_signal(square, centre=(3., 1.))
    with pytest.raises(ValueError, match='angles_rad'):
        boundary.radial_signal(square, angles_rad=[1., 0.])
    with pytest.raises(ValueError, match='spacing'):
        boundary.radial_signal(square, spacing=-1)
    with pytest.raises(ValueError, match='times_s'):
        boundary.radial_signal([square, square], times_s=[1., 0.])
    recorded = boundary.radial_signal([square, [[0, 0], [1, 1]]], errors='record')
    assert_array_equal(recorded.valid, [True, False])
    assert np.isnan(recorded.radii[1]).all()


def test_outer_outline_retains_hole_and_reports_distinction_from_mask():
    y, x = np.indices((81, 81))
    radius = np.hypot(x-40, y-40)
    image = 1-.8*np.exp(-(radius/13)**6)+.85*np.exp(-(radius/3)**6)+.0001*x
    config = boundary.BoundaryConfig(core_boxes=((29,35,37,43),),
                                     roi=(15,66,15,66), iterations=40, min_area_px2=20)
    with pytest.raises(geometry.BoundaryError, match="internal hole"):
        boundary.segment(image, config)
    config = replace(config, hole_policy="outer", temporal_mask_source="outer")
    frame = boundary.segment(image, config)
    assert "internal_hole" in frame.flags
    assert not frame.mask[40, 40]
    assert geometry.polygon_mask(frame.boundary, image.shape)[40, 40]
    sequence = boundary.segment_sequence(np.stack([image]*3), config)
    assert sequence.valid.all()


def test_outer_outline_ignores_a_longer_internal_hole():
    from scipy import ndimage as ndi
    from skimage import measure
    from WaLSAlib import WaLSA_PoreBoundary as implementation

    mask = np.zeros((45, 45), dtype=bool)
    mask[5:40, 5:40] = True
    mask[10:12, 10:35] = False
    mask[12:35, 10:35:2] = False
    outlines = measure.find_contours(mask, .5)
    exterior = measure.find_contours(ndi.binary_fill_holes(mask), .5)[0]
    assert max(map(len, outlines)) > len(exterior)
    config = boundary.BoundaryConfig(
        core_boxes=((6, 8, 6, 8),), upscale=1, hole_policy="outer",
    )
    frame = implementation._finish(
        mask, mask, np.array([[7, 7]]), config, mask.shape, {}, (), prepared=True,
    )
    assert_array_equal(frame.mask, mask)
    assert "internal_hole" in frame.flags
    assert_allclose(frame.metrics["area"], geometry.polygon_area(exterior[:, ::-1]))


def test_persistent_core_propagation_tracks_motion_and_exposure():
    from scipy import ndimage as ndi

    y, x = np.indices((111,131))
    image = 2+.0001*x-.00005*y-.5*np.exp(-((x-55)/12)**4-((y-55)/10)**4)
    config = boundary.BoundaryConfig(
        core_boxes=((50,60,50,60),), roi=(30,81,30,81),
        contrast="local", temporal_method="propagate", hole_policy="outer",
        core_tracking=boundary.CoreTrackingConfig(((55,55),), (9,)),
        registration_min_correlation=.7, min_area_px2=20,
    )
    cube = np.stack([ndi.shift(image, (0,k), order=1, mode="nearest")*(1+.1*k)+k
                     for k in range(4)])
    sequence = boundary.segment_sequence(cube, config)
    assert sequence.valid.all() and sequence.registration_valid.all()
    assert_allclose(sequence.shifts_yx, [[0,1]]*3, atol=.1)
    for k, frame in enumerate(sequence.frames):
        assert_array_equal(frame.seeds[0], [55+k,55])
        assert_array_equal(frame.mask, np.roll(sequence.frames[0].mask, k, axis=1))
        if k:
            assert frame.diagnostics["prior_iou"] == 1.


def test_continuity_refit_flags_genuine_unresolved_area_departure():
    y, x = np.indices((96,116))

    def image(width):
        return (1+.001*x+.0005*y-.78*np.exp(-((x-45)/width)**4-((y-48)/9)**4)
                -.75*np.exp(-((x-75)/7)**4-((y-48)/7)**4))

    config = boundary.BoundaryConfig(
        core_boxes=((41,49,44,52),(72,78,45,51)), roi=(20,95,22,76),
        iterations=40, min_area_px2=20, registration_min_correlation=.6,
        hole_policy="outer", refit_window=5,
    )
    cube = np.stack([image(11)]*2+[image(19)]+[image(11)]*2)
    baseline = boundary.segment_sequence(cube, config)
    result = boundary.segment_sequence(cube, replace(config, refit_area_departures=True))
    assert "unresolved_area_departure" in result.frames[2].flags
    assert result.frames[2].diagnostics["refit_neighbour_count"] == 4
    assert_array_equal(result.frames[2].boundary, baseline.frames[2].boundary)


def test_closed_sample_ellipse_convention():
    theta = np.linspace(0, 2*np.pi, 35, endpoint=False)
    points = np.column_stack((6*np.cos(theta)+.4*np.cos(2*theta), 4*np.sin(theta)))
    closed = np.vstack([points, points[0]])
    # Numerical reference from the original scikit-image 0.25.1 ellipse fit
    # to the supplied closed sample, including the repeated endpoint.
    assert_allclose(geometry.ellipse_eccentricity(closed, include_closing_sample=True),
                    0.7472874882725503, atol=1e-12, rtol=0)
    assert_allclose(geometry.ellipse_eccentricity(closed[::-1], include_closing_sample=True),
                    0.7472874882725503, atol=1e-12, rtol=0)
    assert_allclose(geometry.ellipse_eccentricity(closed), geometry.ellipse_eccentricity(points))


def test_rejected_registration_reinitialises_tracked_contour(monkeypatch, tmp_path):
    import json
    from WaLSAlib import WaLSA_PoreBoundary as implementation

    y, x = np.indices((111,131))
    image = 2+.0001*x-.00005*y-.5*np.exp(-((x-55)/12)**4-((y-55)/10)**4)
    config = boundary.BoundaryConfig(
        core_boxes=((50,60,50,60),), roi=(30,81,30,81),
        contrast="local", temporal_method="propagate", hole_policy="outer",
        core_tracking=boundary.CoreTrackingConfig(((np.int64(55),np.int64(55)),), (np.int64(9),)),
        min_area_px2=20,
    )
    cube = np.stack([image, image*1.1])
    independent = boundary.segment_sequence(cube, config, temporal=False)
    monkeypatch.setattr(implementation, "_register", lambda *args: (np.zeros(2), .1, False))
    result = boundary.segment_sequence(cube, config)
    assert result.valid.all() and not result.registration_valid.any()
    assert {"registration_unavailable", "tracking_reset"} <= set(result.frames[1].flags)
    assert_array_equal(result.frames[1].mask, independent.frames[1].mask)
    output = tmp_path/"tracked.npz"
    result.save(output)
    with np.load(output, allow_pickle=False) as archive:
        settings = json.loads(archive["settings_json"].item())
    assert settings["config"]["core_tracking"]["centres"] == [[55,55]]


@pytest.mark.parametrize("failed_step", ["_prepare_frame", "_component"])
def test_local_refit_without_symmetric_contour_updates(monkeypatch, failed_step):
    from WaLSAlib import _pore_temporal

    y, x = np.indices((96,116))

    def image(width):
        return (1+.001*x+.0005*y-.78*np.exp(-((x-45)/width)**4-((y-48)/9)**4)
                -.75*np.exp(-((x-75)/7)**4-((y-48)/7)**4))

    config = boundary.BoundaryConfig(
        core_boxes=((41,49,44,52),(72,78,45,51)), roi=(20,95,22,76),
        iterations=40, min_area_px2=20, registration_min_correlation=.6,
        hole_policy="outer", refit_window=5, temporal_strength=0.,
    )
    cube = np.stack([image(11)]*2+[image(19)]+[image(11)]*2)
    baseline = boundary.segment_sequence(cube, config)
    # A failed local candidate must retain the valid independent measurement.
    def failed_refit(*args):
        raise geometry.BoundaryError("Refit candidate lost its connected core.")

    monkeypatch.setattr(_pore_temporal, failed_step, failed_refit)
    result = boundary.segment_sequence(cube, replace(config, refit_area_departures=True))
    assert result.registration_valid.all()
    assert "unresolved_area_departure" in result.frames[2].flags
    assert result.frames[2].diagnostics["refit_neighbour_count"] == 4
    assert_array_equal(result.frames[2].boundary, baseline.frames[2].boundary)


def test_constant_registration_region_is_rejected():
    image, config = image_and_config()
    image[:15,:15] = 1.2
    result = boundary.segment_sequence(
        np.stack([image, image]), replace(config, registration_roi=(0,12,0,12)),
    )
    assert result.valid.all()
    assert not result.registration_valid.any()
    assert "registration_unavailable" in result.frames[1].flags
