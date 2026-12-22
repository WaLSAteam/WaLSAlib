# Sᴜɴʀɪꜱᴇ I bright-point tracking

Follow the same compact intensity enhancement through eleven co-registered IMaX continuum, IMaX line-core and SuFI Ca II H exposures. The example was prepared by **Luke Smith, Queen’s University Belfast (QUB), MSc project**.

## Run the notebook

From the repository root in your chosen Python environment:

```bash
pip install . ipykernel
```

**VS Code:** install its Python and Jupyter extensions, open a notebook from `examples/BrightPoints/` and choose **Select Kernel → Python Environments**. Select the environment where you installed WaLSAlib, then run the cells in order or choose **Run All**. Other notebook editors can use the same environment.

**JupyterLab:** launch from the repository root with:

```bash
pip install jupyterlab
cd examples/BrightPoints
python -m jupyterlab
```

Open `Sunrise_I_tracking.ipynb` and run the cells in order. Change `source_frame` to inspect any included exposure from **32 to 42**. The first figure shows the full subfield: greyscale observations above and positive convolved residuals in inferno below, with the same cyan measured boundary on both rows. Clipping of negative residuals affects display only. The second compares area, mean original intensity and plane-of-image speed. The `properties` table contains all target measurements; optional CSV and catalogue exports are commented out.

![Sᴜɴʀɪꜱᴇ I target footprints and intensity centres](../images/examples/brightpoints-sunrise-i-1.png)

![Sᴜɴʀɪꜱᴇ I area, intensity and plane-of-image speed](../images/examples/brightpoints-sunrise-i-2.png)

## Observations and units

The supplied FITS excerpt contains **11 × 101 × 101** original float32 samples per diagnostic. Coordinates are zero-based, with the subfield starting at full-field `(450, 1200)`. The nominal cadence is `1597/48` seconds and the adopted sampling is **14.5 km/pixel**. Eleven exposures span about **5.55 minutes**; the first velocity sample is undefined. Cadence and spatial sampling are adopted values, not inferred by the module. Each diagnostic retains its own input intensity units.

The repository supplies the selected [observational excerpt](https://raw.githubusercontent.com/WaLSAteam/WaLSAlib/main/examples/BrightPoints/data/sunrise_i_frames32_42.fits.gz) and its [provenance](https://github.com/WaLSAteam/WaLSAlib/blob/main/examples/BrightPoints/data/provenance.json) and [acknowledgement](https://github.com/WaLSAteam/WaLSAlib/blob/main/examples/BrightPoints/data/ACKNOWLEDGEMENT.md). Download the example folder from the repository and keep the notebook beside its `data/` directory.

## Interpretation and citation

Inspect the measured contours and property curves before choosing settings for other observations. Use independent polarimetry for a magnetic interpretation. See the [parameter guide](../modules/brightpoints/index.md) and [API reference](../reference/brightpoints.md).

Cite Jafarzadeh et al. (2013), A&A **549**, A116, [doi:10.1051/0004-6361/201220089](https://doi.org/10.1051/0004-6361/201220089), and Crocker & Grier (1996), J. Colloid Interface Sci. **179**, 298–310, [doi:10.1006/jcis.1996.0217](https://doi.org/10.1006/jcis.1996.0217). Retain the Sᴜɴʀɪꜱᴇ funding acknowledgement and Luke Smith’s MSc example credit.

??? note "Notebook notes and attribution"

    {{ notices:Sunrise_I_tracking.ipynb }}

## Source Code

??? source-code "View Python code"

    {{ notebook:Sunrise_I_tracking.ipynb }}

[Notebook: `Sunrise_I_tracking.ipynb`](https://github.com/WaLSAteam/WaLSAlib/blob/main/examples/BrightPoints/Sunrise_I_tracking.ipynb) · [Download notebook](source/brightpoints-sunrise-i.ipynb)
