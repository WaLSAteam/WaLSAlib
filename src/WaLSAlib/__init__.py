# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods: Jafarzadeh et al. (2026), Frontiers in Astronomy and Space Sciences, 13, 1843842; doi:10.3389/fspas.2026.1843842.

"""Auxiliary routines for spectroscopy and solar feature tracking.

Public scientific names accept any capitalisation.
Scientific namespaces and optional dependencies load on demand.
ConvexHull includes the Python Dirichlet eigenfunction solver; convex_hull
is the callable threshold-isophote interface.
"""
from importlib import import_module
from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("WaLSAlib")
except PackageNotFoundError:
    __version__ = "0+unknown"

__all__ = [
    "LineFit", "linefit", "SoFT", "SoFTg", "BrightPoints",
    "ConvexHull", "convex_hull", "PoreBoundary", "guide",
]


def __getattr__(name):
    if name == "guide":
        function = import_module("._guide", __name__).guide
        globals()[name] = function
        return function
    normalized = name.casefold()
    if normalized == "linefit":
        function = import_module(".linefit", __name__).linefit
        globals().update(LineFit=function, linefit=function)
        globals()[name] = function
        return function
    if normalized == "convex_hull":
        function = import_module(".WaLSA_ConvexHull", __name__).WaLSA_ConvexHull
        globals()[name] = function
        return function
    if normalized in {"convexhull", "poreboundary"}:
        canonical = {"convexhull": "ConvexHull", "poreboundary": "PoreBoundary"}[normalized]
        module = import_module("." + canonical, __name__)
        globals()[canonical] = module
        globals()[name] = module
        return module
    if normalized == "brightpoints":
        module = import_module(".brightpoints", __name__)
        globals()["BrightPoints"] = module
        globals()[name] = module
        return module
    if normalized in {"soft", "softg"}:
        canonical = {"soft": "SoFT", "softg": "SoFTg"}[normalized]
        module = import_module("." + canonical, __name__)
        globals()[canonical] = module
        globals()[name] = module
        return module
    if name == "WaLSAtools":
        module = import_module("WaLSAtools")
        globals()[name] = module
        return module
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    return sorted(set(globals()) | {
        "LineFit", "Linefit", "linefit", "SoFT", "Soft", "soft",
        "SoFTg", "Softg", "softg", "BrightPoints", "Brightpoints", "brightpoints",
        "ConvexHull", "convexhull", "convex_hull", "PoreBoundary", "poreboundary", "guide",
    })
