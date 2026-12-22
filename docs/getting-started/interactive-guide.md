# Interactive calling guide

Choose a module and task to see what the routine returns, how to call it with your data, and how to use the result. The guide includes input requirements, keyword defaults and links to the API reference and module guide.

## Terminal

In Python:

```python
from WaLSAlib import guide

guide()
```

Choose a **module**, **task** and **routine** using the numbered menus. Enter **a** to show all parameter descriptions, **b** to go back or **q** to quit. Configuration fields and forwarded keyword options are included.

You can also open the menus from your shell:

```bash
WaLSAlib-guide
```

To print complete guidance for one routine without questions:

```python
guide("BrightPoints", "analyse", interface="terminal")
```

The equivalent shell command is:

```bash
WaLSAlib-guide BrightPoints analyse
```

Module names are case-insensitive. Routine names are listed in the menus.

## Notebooks, including VS Code

For dropdown menus, install the optional notebook support in your notebook’s environment:

```bash
pip install 'WaLSAlib[guide]'
```

For a local source checkout, use `pip install '.[guide]'` from the repository root. In VS Code, select that environment through **Select Kernel → Python Environments**, then restart the kernel after installation.

Run:

```python
from WaLSAlib import guide

guide()
```

Select a module, task and routine. The **What you get** section describes the output, and main workflows include examples for accessing or plotting it. Tick **All parameters** to see complete keyword tables, configuration settings and result fields. Copy a calling example into another cell and provide your own data.

To start at a particular routine:

```python
guide("PoreBoundary", "segment_sequence")
```

If automatic display selection is unsuitable, request `interface="notebook"` for dropdowns or `interface="terminal"` for text. Supplying both a module and routine in terminal mode prints all parameters without prompts.

## Coverage

The guide covers LineFit fitting and profile helpers, SoFT’s main detection and tracking routines, SoFTg’s classical segmentation stages, BrightPoints analysis and configuration, ConvexHull geometry and eigenfunctions, and PoreBoundary segmentation and exports.

Optional SoFT helpers and SoFTg machine-learning or desktop workflows have short notes and links to their [SoFT reference](../reference/soft.md#optional-helpers) and [SoFTg workflow guide](../modules/softg/machine-learning.md). Browsing their notes does not require installing those dependencies.

Defaults come from the installed package. A default of `None` can still require a supplied scientific input: LineFit, for example, needs wavelength arrays and line labels. Check units, input shapes and the linked module guidance before running the copied call.
