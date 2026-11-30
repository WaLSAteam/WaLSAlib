"""Adaptive Voigt spectral line fitting.

The linefit callable is an alias for WaLSA_LineFit in WaLSA_LineFit.py.
"""

from .WaLSA_LineFit import WaLSA_LineFit as linefit

__all__ = ["linefit"]
