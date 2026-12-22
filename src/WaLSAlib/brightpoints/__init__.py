# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods: Jafarzadeh et al. (2013), A&A, 549, A116; doi:10.1051/0004-6361/201220089.
# Crocker & Grier (1996), J. Colloid Interface Sci., 179, 298–310; doi:10.1006/jcis.1996.0217.

"""Compact-feature detection, tracking, association and photometry.

Methods: Jafarzadeh et al. (2013) and Crocker & Grier (1996).
"""
from importlib import import_module

__version__ = "0.2.1"

_EXPORTS = {
    'DetectionConfig': 'detection',
    'detect_frame': 'detection',
    'detect_sequence': 'detection',
    'FilteredFrame': 'filtering',
    'filter_frame': 'filtering',
    'LinkConfig': 'linking',
    'link_sequence': 'linking',
    'AssociationConfig': 'association',
    'select_counterpart': 'association',
    'associate_many': 'association',
    'physical_properties': 'properties',
    'summarise_tracks': 'properties',
    'TrackingResult': 'api',
    'analyse': 'api',
    'save_result': 'io',
    'load_result': 'io',
    'boundary_sensitivity': 'diagnostics',
    'match_times': 'diagnostics',
    'assess_tracks': 'quality',
}
__all__ = list(_EXPORTS)


def __getattr__(name):
    if name not in _EXPORTS:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    try:
        value = getattr(import_module("." + _EXPORTS[name], __name__), name)
    except ModuleNotFoundError as exc:
        if (exc.name or "").split(".")[0] not in {"numpy", "scipy", "pandas", "skimage"}:
            raise
        raise ModuleNotFoundError(
            "BrightPoints requires: pip install WaLSAlib"
        ) from exc
    globals()[name] = value
    return value


def __dir__():
    return sorted(set(globals()) | set(__all__))
