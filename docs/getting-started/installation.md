# Installation

WaLSAlib requires **Python 3.10 or newer**. Python **3.12** is a practical starting point for the notebook and ML workflows; optional dependency availability also depends on Python version and platform.

## Create an environment

Use a virtual environment to keep WaLSAlib and its dependencies together. These examples select Python 3.12 explicitly; install that interpreter or substitute the command for another supported version.

=== "macOS / Linux"

    ```bash
    python3.12 -m venv .venv
    source .venv/bin/activate
    pip install --upgrade pip
    ```

=== "Windows (PowerShell)"

    ```powershell
    py -3.12 -m venv .venv
    .venv\Scripts\Activate.ps1
    pip install --upgrade pip
    ```

## Install from PyPI

```bash
pip install WaLSAlib
```

This installs all WaLSAlib modules and their standard runtime dependencies.

### Check your Python environment

The commands on these pages assume the environment is activated. Check `pip --version` to confirm that it belongs to the intended Python environment before installing. In notebooks, select the kernel belonging to the environment where you installed the package.

## Additional workflow dependencies

Optional extras add notebook guide dropdowns, SoFT’s scientific helpers, SoFTg’s neural-network and annotation workflows, and integration with WaLSAtools. Install the extras needed for your workflow, keeping quotes around bracketed package names in shell commands.

| Dependency extra | Install command | Additional dependencies for |
| --- | --- | --- |
| `guide` | `pip install 'WaLSAlib[guide]'` | [Interactive calling guide](interactive-guide.md) dropdowns in notebooks, including VS Code |
| `soft-extras` | `pip install 'WaLSAlib[soft-extras]'` | SunPy, empirical mode decomposition (EMD), and interactive SoFT helpers |
| `softg` | `pip install 'WaLSAlib[softg]'` | SoFTg neural-network workflows: PyTorch, Lightning, OpenCV, and supporting libraries |
| `softg-gui` | `pip install 'WaLSAlib[softg-gui]'` | Desktop annotation tool; requires a graphical desktop |
| `walsatools` | `pip install 'WaLSAlib[walsatools]'` | Companion wave-analysis package |

Combine extras when needed, for example `pip install 'WaLSAlib[softg,walsatools]'`.

SoFTg neural-network prediction requires compatible model weights in addition to the `softg` extra. PyTorch hardware acceleration depends on the platform and installed build.

### Figure and movie exports

MP4 movie export requires **FFmpeg**. Publication notebooks that export CMYK PDFs also use **Ghostscript**. See the relevant [example guide](../examples/index.md) for export settings.

## Install from a source checkout

```bash
git clone https://github.com/WaLSAteam/WaLSAlib.git
cd WaLSAlib
pip install .
```

See the [development guide](../about/development.md) for development environments and validation tools.

## Verify the installation

Start Python in your activated environment:

```python
import WaLSAlib
from importlib.metadata import version
from WaLSAlib import LineFit, SoFT, SoFTg, BrightPoints, PoreBoundary, ConvexHull

print(version("WaLSAlib"))
print(WaLSAlib.__file__)
print(callable(LineFit))
print(callable(SoFT.detection))
print(callable(SoFTg.segment_solar_granules))
print(callable(BrightPoints.analyse))
print(callable(ConvexHull.solve_eigenfunctions))
print(callable(PoreBoundary.segment))
```

The six interface checks should print `True`.

## Run the repository examples

The notebooks and their input data are available in the [source repository](https://github.com/WaLSAteam/WaLSAlib/tree/main/examples). From the root of a source checkout, in your activated environment, run:

```bash
pip install . ipykernel
```

The `.` selects the project in the current directory, which contains `pyproject.toml` and `examples/`.

**VS Code:** open the repository folder, install the Python and Jupyter extensions and open a notebook from `examples/`. Use **Select Kernel → Python Environments** to select the environment used for installation, then run its cells in order or choose **Run All**. Other notebook editors can use the same environment.

**JupyterLab:** also install `pip install jupyterlab`, then run `python -m jupyterlab` from the repository root and browse to the notebook.

Choose a workflow from the [examples overview](../examples/index.md). Individual example guides describe their input files, execution order and any additional requirements. The [Frontiers notebooks](../examples/frontiers.md), for example, use the `walsatools` extra for plotting and wave analysis.

Before using observations, check [data and units](data-and-units.md) and the relevant [module guide](../modules/index.md). Record the package version, environment, parameters, inputs and any model checkpoint for reproducible work.
