# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods under test: Jafarzadeh et al. (2013), A&A, 549, A116; doi:10.1051/0004-6361/201220089.
# Crocker & Grier (1996), J. Colloid Interface Sci., 179, 298–310; doi:10.1006/jcis.1996.0217.

"""Public alias, lazy-loading and repository observation-integrity contracts."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import pytest


def test_namespace_does_not_load_scientific_dependencies(tmp_path):
    code = """
import sys
from WaLSAlib import BrightPoints, brightpoints, BRIGHTPOINTS
assert BrightPoints is brightpoints is BRIGHTPOINTS
assert not {'numpy', 'scipy', 'pandas', 'skimage', 'torch'} & sys.modules.keys()
"""
    subprocess.run([sys.executable, "-c", code], cwd=tmp_path, check=True)


def test_missing_scikit_image_has_install_hint(tmp_path):
    code = """
import importlib.abc
import sys
class NoImage(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if fullname == 'skimage':
            raise ModuleNotFoundError('missing scikit-image', name='skimage')
sys.meta_path.insert(0, NoImage())
from WaLSAlib import BrightPoints
try:
    BrightPoints.DetectionConfig
except ModuleNotFoundError as exc:
    assert 'WaLSAlib' in str(exc)
else:
    raise AssertionError('Expected dependency guidance')
"""
    subprocess.run([sys.executable, "-c", code], cwd=tmp_path, check=True)


def test_repository_observation_provenance():
    root = Path(__file__).resolve().parents[3]
    folder = root / 'examples/BrightPoints/data'
    if not folder.is_dir():
        pytest.skip('Observational data are repository examples, excluded from distributions.')
    assert {p.name for p in folder.iterdir()} == {'sunrise_i_frames32_42.fits.gz', 'provenance.json', 'ACKNOWLEDGEMENT.md'}
    provenance = json.loads((folder / 'provenance.json').read_text())
    assert provenance['source_frames_zero_based_inclusive'] == [32, 42]
    assert hashlib.sha256((folder / 'sunrise_i_frames32_42.fits.gz').read_bytes()).hexdigest() == provenance['sample_sha256']
    assert 'Luke Smith' in (folder / 'ACKNOWLEDGEMENT.md').read_text()
    notebooks = list((root / 'examples/BrightPoints').glob('*.ipynb'))
    assert {p.name for p in notebooks} == {'Sunrise_I_tracking.ipynb', 'Synthetic_bright_point_recovery.ipynb'}


def test_distribution_audit_rejects_compressed_observations():
    import importlib.util
    root = Path(__file__).resolve().parents[3]
    spec = importlib.util.spec_from_file_location('brightpoints_dist_audit', root / 'tools/check_dist.py')
    audit = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(audit)
    with pytest.raises(ValueError, match='Unexpected release content'):
        audit.check_names(['WaLSAlib/brightpoints/sunrise_i_frames32_42.fits.gz'])
