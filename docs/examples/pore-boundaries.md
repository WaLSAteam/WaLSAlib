# Pore boundaries and eigenfunctions

Open a notebook from `examples/ConvexHull_SolarPore/` in an environment where WaLSAlib is installed. Run its cells in order and keep the accompanying `data/` folder beside it. The [example README](https://github.com/WaLSAteam/WaLSAlib/blob/main/examples/ConvexHull_SolarPore/README.md) lists the input files and setup for VS Code, JupyterLab and other notebook editors.

## Synthetic pore

Measure a known synthetic boundary with symmetric and propagated contours, construct its hull and compare the geometric eigenfunctions.

[Open notebook](https://github.com/WaLSAteam/WaLSAlib/blob/main/examples/ConvexHull_SolarPore/Synthetic_boundaries.ipynb)

![Synthetic pore](../images/examples/pore-synthetic-1.png)

![Synthetic pore](../images/examples/pore-synthetic-2.png)

![Synthetic pore](../images/examples/pore-synthetic-3.png)

??? note "Notebook instructions and references"

    {{ notices:Synthetic_boundaries.ipynb }}

??? example "Notebook code"

    {{ notebook:Synthetic_boundaries.ipynb }}

## Observed frames

Inspect G-band and Ca II K contours, shape measurements and quality flags. The optional sequence example includes the registered and persistent-core configurations. Use scikit-image 0.25.1 to reproduce the boundary measurements of Duckenfield et al. (2027, in prep.).

[Open notebook](https://github.com/WaLSAteam/WaLSAlib/blob/main/examples/ConvexHull_SolarPore/Observed_pore_frames.ipynb)

![Observed frames](../images/examples/pore-observed-1.png)

??? note "Notebook instructions and references"

    {{ notices:Observed_pore_frames.ipynb }}

??? example "Notebook code"

    {{ notebook:Observed_pore_frames.ipynb }}

## G-band eigenfunctions

Trace the supplied masks and calculate the original and convex domain modes, then inspect their MAC and geometric frequency shifts.

[Open notebook](https://github.com/WaLSAteam/WaLSAlib/blob/main/examples/ConvexHull_SolarPore/Figure2_Gband_eigenfunctions.ipynb)

![G-band eigenfunctions](../images/examples/pore-eigenfunctions-1.png)

![G-band eigenfunctions](../images/examples/pore-eigenfunctions-2.png)

![G-band eigenfunctions](../images/examples/pore-eigenfunctions-3.png)

??? note "Notebook instructions and references"

    {{ notices:Figure2_Gband_eigenfunctions.ipynb }}

??? example "Notebook code"

    {{ notebook:Figure2_Gband_eigenfunctions.ipynb }}

See the [ConvexHull](../convex_hull.md), [PoreBoundary](../pore_boundary.md) and [eigenfunction](../eigenfunctions.md) guides for parameters and units.
