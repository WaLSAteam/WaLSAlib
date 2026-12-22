# Licence and Credits

## WaLSAlib

Native WaLSAlib source, including LineFit, is provided under the **Apache License, Version 2.0**. SoFT and SoFTg are bundled under **GPLv3**. The combined package metadata records **`Apache-2.0 AND GPL-3.0-only`**, representing both sets of obligations.

The repository’s [third-party notices](https://github.com/WaLSAteam/WaLSAlib/blob/main/THIRD_PARTY_NOTICES.md) describe attribution, source snapshots, and runtime adaptations. Retain the applicable notices and corresponding source when redistributing the combined package as described there.

### Native-code licence

??? note "Apache License, Version 2.0 — repository text"

    {{ license_text }}

### Bundled components

- [SoFT source and licence](https://github.com/WaLSAteam/WaLSAlib/tree/main/vendor/SoFT)
- [SoFTg source and licence](https://github.com/WaLSAteam/WaLSAlib/tree/main/vendor/SoFTg)

Dependency packages, observational datasets, and user-supplied weights retain their own licences. Follow the notebook-specific notices before reusing publication figures.

---

## Documentation

This documentation is generated with [MkDocs](https://www.mkdocs.org) from Markdown sources. Its site design reuses the customised [Material for MkDocs](https://github.com/squidfunk/mkdocs-material) theme from [WaLSAtools](https://github.com/WaLSAteam/WaLSAtools).

MkDocs is developed by Tom Christie and contributors. Material for MkDocs is developed by Martin Donath and contributors. Their original notices are retained in the bundled theme and the documentation tooling licences.

The WaLSAlib logo identifies the library. The LineFit worked-example images and source are extracted from the repository notebooks, and the SoFT example is attributed to its upstream authors.

??? note "Material for MkDocs — retained licence notice"

    {{ material_license }}

Example provenance records identify notebook files, source extracts, saved figures and any companion data: [LineFit](../examples/source/linefit-provenance.json), [SoFT](../examples/source/soft-notebooks-provenance.json), [BrightPoints](../examples/source/brightpoints-provenance.json) and [pore boundaries/eigenfunctions](../examples/source/boundary-provenance.json).
