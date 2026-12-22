# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0

"""Explicit module selection for source and wheel distributions."""
from pathlib import Path
import shutil
from setuptools.command.build_py import build_py


class ReleaseBuildPy(build_py):
    # Modules included in the public distribution.
    _native = {
        "WaLSAlib": {
            "__init__", "_guide", "_guide_source", "_guide_catalogue",
            "SoFT", "SoFTg", "ConvexHull", "PoreBoundary",
            "WaLSA_ConvexHull", "WaLSA_PoreBoundary", "WaLSA_Eigenfunctions", "_pore_temporal",
        },
        "WaLSAlib.brightpoints": {
            '__init__', 'api', 'association', 'detection',
            'diagnostics', 'evaluation', 'filtering', 'io',
            'linking', 'properties', 'quality', 'temporal', 'validation',
        },
        "WaLSAlib.linefit": {"__init__", "WaLSA_LineFit"},
        "WaLSAlib._vendor": {"__init__"},
        "WaLSAlib._vendor.soft": {"__init__", "soft", "extras"},
        "WaLSAlib._vendor.softg": {
            "__init__", "dataset", "granule_detection_lib", "label_tool",
            "losses", "model", "predict", "train", "utils",
        },
    }

    def find_package_modules(self, package, package_dir):
        return [item for item in super().find_package_modules(package, package_dir)
                if item[1] in self._native.get(package, set())]

    def run(self):
        # Clear staging to prevent obsolete modules from entering the wheel.
        staged = Path(self.build_lib) / "WaLSAlib"
        if staged.resolve() == Path("src/WaLSAlib").resolve():
            raise ValueError("Build output must not replace the source package")
        if staged.exists():
            shutil.rmtree(staged)
        super().run()
