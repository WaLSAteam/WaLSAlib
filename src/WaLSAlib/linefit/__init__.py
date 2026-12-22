# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods: Jafarzadeh et al. (2026), Frontiers in Astronomy and Space Sciences, 13, 1843842; doi:10.3389/fspas.2026.1843842.

"""Adaptive Voigt spectral line fitting.

The linefit callable is an alias for WaLSA_LineFit in WaLSA_LineFit.py.
"""

from .WaLSA_LineFit import WaLSA_LineFit as linefit

__all__ = ["linefit"]
