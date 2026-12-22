# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0

"""Explicit, portable exports with mask geometry, parameters and source hashes."""
from pathlib import Path
import hashlib,json,platform
import numpy as np
import pandas as pd
from .api import TrackingResult


def _json_value(value):
    """Convert NumPy scalars, sequences and non-finite parameters for strict JSON."""
    if isinstance(value,dict):return {k:_json_value(v) for k,v in value.items()}
    if isinstance(value,(tuple,list)):return [_json_value(v) for v in value]
    if isinstance(value,(float,np.floating)) and not np.isfinite(value):return str(float(value))
    if isinstance(value,np.generic):return value.item()
    return value


def save_result(result,directory,overwrite=False):
    """Save CSV tables, integer-indexed NPZ masks and JSON metadata, on request.

    No observations are copied. Source hashes identify the implementation;
    provenance does not assert an input-data checksum unless supplied by caller.
    """
    path=Path(directory)
    names=['detections.csv','tracks.csv','links.csv','events.csv','summary.csv','masks.npz','metadata.json']
    if not overwrite and any((path/name).exists() for name in names):
        raise FileExistsError('Result already exists; choose a fresh directory or overwrite=True.')
    path.mkdir(parents=True,exist_ok=True)
    for name in names[:5]:getattr(result,name[:-4]).to_csv(path/name,index=False)
    np.savez_compressed(path/'masks.npz',**{str(k):v for k,v in enumerate(result.masks)})
    meta=dict(result.provenance,python=platform.python_version(),
        source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in Path(__file__).parent.glob('*.py')})
    meta['output_sha256']={name:hashlib.sha256((path/name).read_bytes()).hexdigest() for name in names[:-1]}
    (path/'metadata.json').write_text(json.dumps(_json_value(meta),indent=2,allow_nan=False))


def load_result(directory):
    """Read an explicit export and verify table/mask checksums before use."""
    path=Path(directory);meta=json.loads((path/'metadata.json').read_text())
    if meta['schema_version']!=1:raise ValueError('Unsupported result schema.')
    for name,digest in meta['output_sha256'].items():
        if hashlib.sha256((path/name).read_bytes()).hexdigest()!=digest:raise ValueError(f'Checksum failed: {name}')
    tables={name:pd.read_csv(path/f'{name}.csv') for name in ('detections','tracks','links','events','summary')}
    with np.load(path/'masks.npz',allow_pickle=False) as archive:
        masks=tuple(archive[str(k)] for k in range(len(archive.files)))
    for mask in masks:mask.setflags(write=False)
    return TrackingResult(**tables,masks=masks,shape=tuple(meta['shape']),origin=tuple(meta['origin']),provenance=meta)
