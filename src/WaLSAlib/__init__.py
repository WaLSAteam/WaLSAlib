"""Auxiliary routines for spectroscopy and solar feature tracking.

Public fitting and tracking names accept any capitalization.
Tracking namespaces and optional dependencies load on demand.
"""
from importlib import import_module
from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("WaLSAlib")
except PackageNotFoundError:
    __version__ = "0+unknown"

__all__ = ["LineFit", "linefit", "SoFT", "SoFTg"]


def __getattr__(name):
    normalized = name.casefold()
    if normalized == "linefit":
        function = import_module(".linefit", __name__).linefit
        globals().update(LineFit=function, linefit=function)
        globals()[name] = function
        return function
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
        "SoFTg", "Softg", "softg",
    })
