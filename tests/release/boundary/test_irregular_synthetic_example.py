# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods under test: Duckenfield et al. (2027, in prep.).
# Aldhafeeri et al. (2021), ApJ, 912, 50; doi:10.3847/1538-4357/abec7a.
# Aldhafeeri et al. (2022), ApJ, 938, 32; doi:10.3847/1538-4357/ac912b.

"""The synthetic pore is compact but retains visible, moderate concavities."""

import numpy as np

from WaLSAlib import ConvexHull, PoreBoundary

def _synthetic_sequence(nframes=24):
    """Compact, moderately irregular pore and a separate neighbouring dark core.

    The fixed outline contains two smooth indentations and small corrugations.
    It is specified geometrically, independently of any modal comparison.
    """
    from scipy import ndimage as ndi
    from WaLSAlib import ConvexHull

    if not isinstance(nframes, int) or isinstance(nframes, bool) or nframes < 1:
        raise ValueError("nframes must be a positive integer.")
    theta = np.linspace(0, 2*np.pi, 256, endpoint=False)
    wrap = lambda angle: np.arctan2(np.sin(angle), np.cos(angle))
    radius = 26*(1+.09*np.cos(3*theta+.4)+.04*np.sin(7*theta-.2)
                 -.45*np.exp(-.5*(wrap(theta-.5)/.30)**2)
                 -.35*np.exp(-.5*(wrap(theta-3.9)/.30)**2))
    vertices = np.column_stack((1.08*radius*np.cos(theta), .95*radius*np.sin(theta)))
    rng = np.random.default_rng(42)
    y, x = np.indices((128,160))
    cube = []
    for t in range(nframes):
        phase = 2*np.pi*t/max(32, nframes)
        centre = np.array([66+.4*np.sin(phase), 66+.3*np.cos(phase)])
        target = ConvexHull.polygon_mask(centre+vertices*(1+.025*np.sin(phase)), y.shape)
        neighbour = (x-120)**2+(y-54)**2 < 8**2
        image = (1+.001*x+.0005*y-.78*ndi.gaussian_filter(target.astype(float), .8)
                 -.72*ndi.gaussian_filter(neighbour.astype(float), .8))
        image += rng.normal(0, .004, image.shape)
        cube.append((1+.08*np.sin(t))*image+.025*t)
    return np.asarray(cube)


def test_synthetic_pore_is_concave_and_companion_is_excluded():
    cube = _synthetic_sequence(3)
    config = PoreBoundary.BoundaryConfig(core_boxes=((63,68,64,69),(116,124,50,58)), roi=(24,141,25,108))
    result = PoreBoundary.segment_sequence(cube, config, cadence_s=2.11)
    assert result.valid.all()
    for frame in result.frames:
        assert frame.mask[66,66] and not frame.mask[54,120]
        assert .90 < frame.metrics['solidity'] < .98
        assert 1.02 < frame.metrics['hull_area']/frame.metrics['area'] < 1.12
    # Compare the fixed, image-derived domains without changing them in
    # response to MAC. Inclusion must lower the first eigenvalue.
    pair = ConvexHull.compare_eigenfunctions((result.frames[0].boundary-[66,66])/60, resolution=100, n_modes=3)
    assert pair.comparison.eigenvalues[0] < pair.original.eigenvalues[0]
    assert np.isfinite(pair.mac).all()
