# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods under test: Duckenfield et al. (2027, in prep.).
# Kittler & Illingworth (1986); doi:10.1016/0031-3203(86)90030-0.
# Otsu (1979); doi:10.1109/TSMC.1979.4310076.

"""Geometry, sampling, threshold and modal-comparison reference checks."""
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
import pytest

from WaLSAlib.WaLSA_ConvexHull import (
    convex_boundary_radial, curvelength, densify_boundary,
    modal_assurance_criterion, polygon_area, threshold_intensity,
)

DATA = Path(__file__).parent / 'data' / 'geometry_reference'


def load(name):
    return np.loadtxt(DATA / (name + '.txt'))


def test_reference_geometry_and_sampling():
    polygon = load('polygon')
    area, length = load('geometry')
    assert_allclose(polygon_area(polygon), area, rtol=1e-12)
    assert_allclose(curvelength(polygon), length, rtol=2e-7)
    dense = densify_boundary(polygon, 25)
    assert_allclose(dense, load('dense'), atol=0, rtol=0)
    radial = convex_boundary_radial(dense, [2, 2], 37,
                                   method='linear', endpoint=True, legacy_padding=True)
    # The source stores points/trigonometry in single precision.
    assert_allclose(radial, load('radial'), atol=3e-6, rtol=0)


def test_reference_met_and_otsu():
    values = load('intensities')
    for method, expected in zip(('met', 'otsu'), load('thresholds')):
        actual = threshold_intensity(values, method=method, bin_width=0.25)
        assert_allclose(actual.threshold, expected, atol=1e-12, rtol=0)


@pytest.mark.parametrize('case,policy', [('finite', 'raise'), ('nan', 'idl')])
def test_reference_complex_mac(case, policy):
    fields = load('modes_' + case).reshape(3, 4, 3, 4)
    u = fields[..., 0] + 1j * fields[..., 1]
    v = fields[..., 2] + 1j * fields[..., 3]
    mask = np.ones((3, 4), bool)
    mask[2, 3] = False
    result = modal_assurance_criterion(u, v, mask, nan_policy=policy)
    assert_allclose(result, load('mac_' + case), atol=2e-14, rtol=2e-13)
    if case == 'nan':
        common = modal_assurance_criterion(u, v, mask, nan_policy='omit')
        assert not np.allclose(common, result)


def test_nan_norms_are_independent_and_invalid_modes_rejected():
    u = np.array([[1., 2.], [2., np.nan], [np.nan, 3.]])
    v = np.array([[2., 1.], [np.nan, 1.], [3., 2.]])
    mac = modal_assurance_criterion(u, v, nan_policy='idl')
    # First pair: numerator 2**2, norms (1+4)*(4+9).
    assert_allclose(mac[0, 0], 4 / 65)
    with pytest.raises(ValueError, match='zero-norm'):
        modal_assurance_criterion(u * np.nan, v, nan_policy='idl')
    u[0, 0] = np.inf
    with pytest.raises(ValueError, match='infinities'):
        modal_assurance_criterion(u, v, nan_policy='idl')


def test_grid_validation_detects_same_shape_misregistration():
    modes = np.ones((3, 4, 2))
    y, x = np.arange(3), np.arange(4)
    assert_allclose(modal_assurance_criterion(modes, modes, grid_u=(y, x), grid_v=(y, x)), 1)
    with pytest.raises(ValueError, match='coordinates differ'):
        modal_assurance_criterion(modes, modes, grid_u=(y, x), grid_v=(y, x + 1))
    with pytest.raises(ValueError, match='both'):
        modal_assurance_criterion(modes, modes, grid_u=(y, x))
    with pytest.raises(ValueError, match='per spatial axis'):
        modal_assurance_criterion(modes, modes, grid_u=(x,), grid_v=(x,))
    with pytest.raises(ValueError, match='finite real vectors'):
        modal_assurance_criterion(modes, modes, grid_u=(x, y), grid_v=(x, y))
    transposed = modes.transpose(2, 0, 1)
    assert_allclose(modal_assurance_criterion(transposed, transposed, mode_axis=0,
                                             grid_u=(y, x), grid_v=(y, x)), 1)
