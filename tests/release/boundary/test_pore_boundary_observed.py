# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods under test: Duckenfield et al. (2027, in prep.).
# Otsu (1979); doi:10.1109/TSMC.1979.4310076.
# Chan & Vese (2001); doi:10.1109/83.902291.
# Márquez-Neila et al. (2014); doi:10.1109/TPAMI.2013.106.

"""Boundary measurements on the observed example frames."""
from pathlib import Path
import hashlib
import json

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.spatial.distance import directed_hausdorff
import skimage

from WaLSAlib import ConvexHull, PoreBoundary

DATA = Path(__file__).resolve().parents[3]/'examples'/'ConvexHull_SolarPore'/'data'


@pytest.mark.skipif(not (DATA/'observed_frames.npz').exists(), reason='Observed excerpts are repository examples, not runtime resources.')
def test_gband_reference_matches_independent_image_defined_mask():
    provenance = json.loads((DATA/'provenance.json').read_text())
    source = next(row for row in provenance['frames'] if row['key'] == 'Gband_0864')
    with np.load(DATA/'observed_frames.npz', allow_pickle=False) as archive:
        image = archive['Gband_0864']
    assert hashlib.sha256(image.tobytes()).hexdigest() == source['array_sha256']
    config = PoreBoundary.BoundaryConfig(
        core_boxes=((54,74,65,79),(81,99,54,70),(70,84,83,97)), roi=(35,115,40,110),
    )
    frame = PoreBoundary.segment(image, config)
    reference = np.loadtxt(DATA/'Gband_0864_reference_boundary.csv', delimiter=',')
    expected_mask = ConvexHull.polygon_mask(reference, image.shape)
    # Exact replay is checked with the reference morphology implementation.
    # Across supported versions, test feature identity and a one-native-pixel
    # geometric bound: small changes in morphological operators can move a
    # subpixel contour without changing the feature being measured.
    if skimage.__version__ == '0.25.1':
        assert hashlib.sha256(frame.mask.tobytes()).hexdigest() == source['independent_native_mask_sha256']
        assert_allclose(frame.metrics['area'], 592.375, atol=1e-12)
    distance = max(directed_hausdorff(frame.boundary, reference)[0], directed_hausdorff(reference, frame.boundary)[0])
    assert distance <= 1.
    assert (frame.mask & expected_mask).sum()/(frame.mask | expected_mask).sum() >= .99
    assert_allclose(frame.metrics['area'], 592.375, rtol=.01)
    assert_allclose(frame.metrics['solidity'], .8994116530650977, rtol=.01)
