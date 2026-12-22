# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0

"""Namespace identity, lazy loading and optional-dependency diagnostics."""
import itertools
import os
import subprocess
import sys

import pytest


@pytest.mark.parametrize('canonical', ['ConvexHull', 'PoreBoundary'])
def test_public_capitalisation_aliases(canonical):
    import WaLSAlib
    namespace = getattr(WaLSAlib, canonical)
    for letters in itertools.product(*[(c.lower(), c.upper()) for c in canonical]):
        assert getattr(WaLSAlib, ''.join(letters)) is namespace


@pytest.mark.parametrize('name', ['cOnVeXhUlL', 'pOrEbOuNdArY'])
def test_first_namespace_import_is_lazy(name):
    command = f'''
import sys
import WaLSAlib
assert not {{'skimage','scipy','matplotlib','WaLSAtools'}} & sys.modules.keys()
from WaLSAlib import {name}
assert not {{'torch','lightning','cv2','sunpy','WaLSAtools'}} & sys.modules.keys()
'''
    subprocess.run([sys.executable, '-c', command], check=True)


def test_missing_boundary_dependency_has_installation_guidance():
    command = '''
import sys
class MissingSegmentation:
    def find_spec(self, fullname, path=None, target=None):
        if fullname == 'skimage' or fullname.startswith('skimage.'):
            raise ModuleNotFoundError('missing segmentation dependency', name='skimage')
sys.meta_path.insert(0, MissingSegmentation())
from WaLSAlib import ConvexHull
assert ConvexHull.polygon_area([[0,0],[1,0],[1,1],[0,1]]) == 1
try:
    from WaLSAlib import PoreBoundary
except ModuleNotFoundError as error:
    assert "pip install WaLSAlib" in str(error)
else:
    raise AssertionError('Expected a missing-dependency error')
'''
    subprocess.run([sys.executable, '-c', command], check=True)
