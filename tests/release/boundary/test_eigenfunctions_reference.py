# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods under test: Duckenfield et al. (2027, in prep.).
# Aldhafeeri et al. (2021), ApJ, 912, 50; doi:10.3847/1538-4357/abec7a.
# Aldhafeeri et al. (2022), ApJ, 938, 32; doi:10.3847/1538-4357/ac912b.

"""Eigenfunction comparisons against archived fields and frequencies."""

from pathlib import Path
import hashlib
import json

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from WaLSAlib import ConvexHull as ch

DATA = Path(__file__).resolve().parents[3]/'examples/ConvexHull_SolarPore/data/Figure2_Gband'


@pytest.mark.skipif(not (DATA/'reference.npz').exists(), reason='Observed reference fields are repository example data.')
def test_gband_figure2_matches_matlab_operator_fields_and_mac():
    provenance = json.loads((DATA/'provenance.json').read_text())
    for name, digest in provenance['included_files_sha256'].items():
        assert hashlib.sha256((DATA/name).read_bytes()).hexdigest() == digest
    with np.load(DATA/'reference.npz', allow_pickle=False) as archive:
        s = {k:archive[k] for k in archive.files}
    grid = ch.EigenfunctionGrid(s['x'], s['y'])
    result = ch.compare_eigenfunctions(s['original_boundary'], s['comparison_boundary'], grid=grid, mass=float(s['mass']))
    expected_mask = np.zeros(grid.shape, bool)
    rows, columns = s['sample_rows'], s['sample_columns']
    expected_mask[rows, columns] = True
    assert_array_equal(result.original.domain_mask, expected_mask)
    assert_allclose(result.original.frequencies, s['original_frequency'], rtol=1e-9)
    assert_allclose(result.comparison.frequencies, s['comparison_frequency'], rtol=1e-9)
    reference_mac = ch.modal_assurance_criterion(s['matlab_original_modes'], s['matlab_comparison_modes'])
    assert_allclose(result.mac, reference_mac, atol=1e-8, rtol=0)
    assert_allclose(result.frequency_shifts_percent, s['frequency_shifts_percent'], atol=1e-8)
    for modes, reference in ((result.original.modes, s['matlab_original_modes']),
                             (result.comparison.modes, s['matlab_comparison_modes'])):
        # Eigenvector sign is arbitrary; MAC tests spatial agreement without
        # imposing the sign of the independently generated reference vectors.
        own_mac = ch.modal_assurance_criterion(modes[rows, columns], reference)
        assert_allclose(own_mac.diagonal(), 1, atol=1e-9)
    assert np.max(result.original.relative_residuals) < 1e-7
    assert np.max(result.comparison.relative_residuals) < 1e-7


@pytest.mark.skipif(not (DATA/'reference.npz').exists(), reason='Observed reference fields are repository example data.')
def test_raster_outline_reproduces_reference_eigenfunction_domains():
    from PIL import Image

    provenance = json.loads((DATA/'provenance.json').read_text())
    with np.load(DATA/'reference.npz', allow_pickle=False) as archive:
        for image_name, key in [('original_mask.png', 'original_boundary'),
                                ('convex_mask.png', 'comparison_boundary')]:
            mask = np.asarray(Image.open(DATA/image_name)) > 127
            actual = ch.raster_outline(np.rot90(mask), upscale=3)+1
            expected = np.rint(archive[key]*provenance['normalisation_scale']).astype(int)
            if np.array_equal(expected[0], expected[-1]):
                expected = expected[:-1]
            def edges(points):
                return {tuple(sorted((tuple(a), tuple(b)))) for a,b in
                        zip(points, np.roll(points, -1, axis=0))}
            assert edges(actual) == edges(expected)
