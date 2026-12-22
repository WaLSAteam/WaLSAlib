# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0
# Methods: Duckenfield et al. (2027, in prep.).
# Kittler & Illingworth (1986); doi:10.1016/0031-3203(86)90030-0.
# Otsu (1979); doi:10.1109/TSMC.1979.4310076.
# Aldhafeeri et al. (2021), ApJ, 912, 50; doi:10.3847/1538-4357/abec7a.
# Aldhafeeri et al. (2022), ApJ, 938, 32; doi:10.3847/1538-4357/ac912b.

"""Geometry and modal comparisons for irregular, simply connected features.

Use ``analyse_image`` for threshold-defined intensity contours, or pass an
independently measured polygon to ``get_convex_hull``. Active-contour boundary
identification is available separately through :mod:`WaLSAlib.PoreBoundary`.
Use ``solve_eigenfunctions`` or ``compare_eigenfunctions`` for the native
Dirichlet domain solver and original/convex MAC comparison. Method citations
are recorded in :mod:`WaLSAlib.WaLSA_Eigenfunctions`. Images use (y, x) indexing;
polygon vertices are (x, y) pixel coordinates.
"""

from .WaLSA_ConvexHull import *
from .WaLSA_ConvexHull import __all__ as _geometry_exports
from .WaLSA_ConvexHull import WaLSA_ConvexHull as analyse_image
from .WaLSA_Eigenfunctions import *
from .WaLSA_Eigenfunctions import __all__ as _eigenfunction_exports

__all__ = [*_geometry_exports, *_eigenfunction_exports, "analyse_image"]
