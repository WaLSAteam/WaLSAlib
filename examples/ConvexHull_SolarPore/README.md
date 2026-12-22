# Pore boundaries and eigenfunctions

From the repository root in your chosen Python environment:

```bash
pip install . ipykernel
```

**VS Code:** install its Python and Jupyter extensions, open a notebook from `examples/ConvexHull_SolarPore/` and choose **Select Kernel → Python Environments**. Select the environment where you installed WaLSAlib, then run the cells in order or choose **Run All**. Other notebook editors can use the same environment.

**JupyterLab:** launch from the repository root with:

```bash
pip install jupyterlab
cd examples/ConvexHull_SolarPore
python -m jupyterlab
```

Select the environment where WaLSAlib is installed, then run a notebook from its first cell:

| Notebook | Workflow |
| --- | --- |
| `Synthetic_boundaries.ipynb` | Measure an irregular synthetic pore with symmetric and propagated contours, construct its hull, compare eigenfunctions and save a boundary movie |
| `Observed_pore_frames.ipynb` | Measure G-band and Ca II K contours, inspect shape measurements and quality flags, and configure sequence extraction |
| `Figure2_Gband_eigenfunctions.ipynb` | Trace the supplied G-band masks, calculate their eigenfunctions and compare their MAC and geometric frequencies |

Example inputs are in `data/`; figures and measurements are saved under `outputs/`. Keep these folders alongside the notebooks. The optional full-sequence cell needs your own FITS cube. Use `pip install scikit-image==0.25.1` to reproduce the boundary measurements of Duckenfield et al. (2027, in prep.). MP4 export requires FFmpeg.

See the [ConvexHull](../../docs/convex_hull.md), [PoreBoundary](../../docs/pore_boundary.md) and [eigenfunction](../../docs/eigenfunctions.md) guides for parameters and units. Data descriptions are in [data/README.md](data/README.md) and [data/Figure2_Gband/README.md](data/Figure2_Gband/README.md).

Methods: Duckenfield et al. (2027, in prep.); [Aldhafeeri et al. (2021)](https://doi.org/10.3847/1538-4357/abec7a); [Aldhafeeri et al. (2022)](https://doi.org/10.3847/1538-4357/ac912b). BibTeX entries are in `references.bib`.
