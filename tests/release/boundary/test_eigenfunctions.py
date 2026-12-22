# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods under test: Duckenfield et al. (2027, in prep.).
# Aldhafeeri et al. (2021), ApJ, 912, 50; doi:10.3847/1538-4357/abec7a.
# Aldhafeeri et al. (2022), ApJ, 938, 32; doi:10.3847/1538-4357/ac912b.

"""Independent analytic and numerical checks of planar Dirichlet modes."""

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal
from scipy.special import jn_zeros

from WaLSAlib import ConvexHull as ch


RECTANGLE = np.array([[0., 0.], [2., 0.], [2., 1.], [0., 1.]])
CONCAVE = np.array([[0., 0.], [3., 0.], [3., 1.], [1., 1.], [1., 3.], [0., 3.]])


def test_rectangle_matches_exact_discrete_eigenvalues_and_sine_fields():
    h = .025
    grid = ch.EigenfunctionGrid(np.arange(81)*h, np.arange(41)*h)
    result = ch.solve_eigenfunctions(RECTANGLE, grid=grid, n_modes=5)
    expected = sorted((4/h**2*(np.sin(i*np.pi/160)**2+np.sin(j*np.pi/80)**2), i, j)
                      for i in range(1, 8) for j in range(1, 8))[:5]
    assert_allclose(result.eigenvalues, [row[0] for row in expected], rtol=2e-12)
    y, x = np.meshgrid(grid.y, grid.x, indexing='ij')
    sine = np.sin(np.pi*x/2)*np.sin(np.pi*y)
    mac = ch.modal_assurance_criterion(result.modes[..., :1], sine[..., None], result.domain_mask)
    assert_allclose(mac, 1, atol=1e-13)
    assert not result.interior_mask[0].any() and not result.interior_mask[:, -1].any()
    assert result.domain_mask.all()
    assert_allclose(result.modes[~result.interior_mask], 0)
    assert np.max(result.relative_residuals) < 1e-9


def test_rectangle_converges_to_continuous_solution():
    exact = np.pi**2*(1/2**2+1)
    errors = []
    for h in (.1, .05):
        grid = ch.EigenfunctionGrid(np.arange(round(2/h)+1)*h, np.arange(round(1/h)+1)*h)
        result = ch.solve_eigenfunctions(RECTANGLE, grid=grid, n_modes=1)
        errors.append(abs(result.eigenvalues[0]-exact))
    assert errors[1] < .26*errors[0]  # second-order five-point stencil


def test_disc_matches_bessel_fundamental_and_degenerate_pair():
    theta = np.linspace(0, 2*np.pi, 721)[:-1]
    circle = np.column_stack((np.cos(theta), np.sin(theta)))
    result = ch.solve_eigenfunctions(circle, resolution=120, n_modes=3)
    assert_allclose(result.eigenvalues[0], jn_zeros(0, 1)[0]**2, rtol=.025)
    assert_allclose(result.eigenvalues[1:], jn_zeros(1, 1)[0]**2, rtol=.025)
    assert abs(result.eigenvalues[1]/result.eigenvalues[2]-1) < .002


def test_mass_shift_changes_values_without_changing_eigenspace():
    grid = ch.make_eigenfunction_grid(RECTANGLE, resolution=50)
    plain = ch.solve_eigenfunctions(RECTANGLE, grid=grid, n_modes=3)
    shifted = ch.solve_eigenfunctions(RECTANGLE, grid=grid, n_modes=3, mass=.5)
    assert_allclose(shifted.eigenvalues, plain.eigenvalues-.25, atol=1e-12)
    assert_allclose(ch.modal_assurance_criterion(plain.modes, shifted.modes, plain.domain_mask).diagonal(), 1)
    zero = ch.solve_eigenfunctions(RECTANGLE, grid=grid, n_modes=1, mass=np.sqrt(plain.eigenvalues[0]))
    assert abs(zero.eigenvalues[0]) < 1e-10
    negative = ch.solve_eigenfunctions(RECTANGLE, grid=grid, n_modes=2, mass=100.)
    assert (negative.eigenvalues < 0).all() and np.isnan(negative.frequencies).all()


def test_containment_decreases_eigenvalues_and_preserves_common_grid():
    pair = ch.compare_eigenfunctions(CONCAVE, resolution=90, n_modes=5)
    assert_array_equal(pair.original.grid.x, pair.comparison.grid.x)
    assert np.all(pair.comparison.eigenvalues <= pair.original.eigenvalues+1e-9)
    assert (pair.frequency_shifts_percent <= 0).all()
    assert pair.mac.shape == (5, 5) and np.all((pair.mac >= 0) & (pair.mac <= 1))
    assert ch.polygon_area(CONCAVE)/ch.polygon_area(ch.get_convex_hull(CONCAVE)) == 5/7


def test_scaling_and_translation_use_explicit_coordinate_units():
    h = .05
    grid = ch.make_eigenfunction_grid(RECTANGLE, spacing=h)
    original = ch.solve_eigenfunctions(RECTANGLE, grid=grid, n_modes=3)
    translated_grid = ch.EigenfunctionGrid(grid.x+8, grid.y-5)
    translated = ch.solve_eigenfunctions(RECTANGLE+[8, -5], grid=translated_grid, n_modes=3)
    scaled_grid = ch.EigenfunctionGrid(grid.x*3, grid.y*3)
    scaled = ch.solve_eigenfunctions(RECTANGLE*3, grid=scaled_grid, n_modes=3)
    assert_allclose(original.eigenvalues, translated.eigenvalues, rtol=1e-12)
    assert_allclose(scaled.eigenvalues, original.eigenvalues/9, rtol=1e-12)


def test_safe_export_and_deterministic_signs(tmp_path):
    result = ch.solve_eigenfunctions(CONCAVE, resolution=50, n_modes=3)
    for k in range(3):
        vector = result.modes[..., k][result.interior_mask]
        assert vector[np.argmax(abs(vector))] > 0
        assert_allclose(np.linalg.norm(vector), 1)
    result.save(tmp_path/'modes.npz')
    with np.load(tmp_path/'modes.npz', allow_pickle=False) as archive:
        assert_allclose(archive['eigenvalues'], result.eigenvalues)
        assert archive['schema_version'] == 1


@pytest.mark.parametrize('kwargs', [{'n_modes': 0}, {'n_modes': True}, {'mass': np.nan}, {'spacing': 0}, {'max_interior_points': 5}])
def test_invalid_parameters_raise(kwargs):
    with pytest.raises(ValueError):
        ch.solve_eigenfunctions(RECTANGLE, **kwargs)


def test_clipped_and_degenerate_domains_fail_explicitly():
    with pytest.raises(ValueError):
        ch.solve_eigenfunctions([[0, 0], [1, 1], [2, 2]])
    with pytest.raises(ValueError, match='contain'):
        ch.solve_eigenfunctions(RECTANGLE, grid=ch.EigenfunctionGrid(np.linspace(0, 1, 20), np.linspace(0, 1, 20)))
    with pytest.raises(ValueError, match='uniformly'):
        ch.EigenfunctionGrid([0, 1, 3], [0, 1, 2])
    with pytest.raises(ValueError, match='max_grid_points'):
        ch.make_eigenfunction_grid(RECTANGLE, spacing=1e-10)
    with pytest.raises(ValueError, match='not both'):
        ch.solve_eigenfunctions(RECTANGLE, grid=ch.make_eigenfunction_grid(RECTANGLE), spacing=.1)


def test_raster_outline_exterior_pixel_centres():
    from scipy import ndimage as ndi

    mask = np.zeros((12, 14), bool)
    mask[3:9, 4:10] = True
    mask[3:5, 4:6] = False
    points = ch.raster_outline(mask)
    expected = np.argwhere(ndi.binary_dilation(mask) & ~mask)[:, ::-1]
    assert set(map(tuple, points)) == set(map(tuple, expected))
    assert np.max(np.abs(points-np.roll(points, 1, axis=0))) == 1
    enlarged = ch.raster_outline(mask, upscale=3)
    assert ch.polygon_area(enlarged) > ch.polygon_area(points)
    with pytest.raises(ValueError, match="binary"):
        ch.raster_outline(mask.astype(float)*2)
    with pytest.raises(ValueError, match="surrounded"):
        ch.raster_outline(np.ones((8, 8), bool))
