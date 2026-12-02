# License and Credits

## WaLSAlib

Native WaLSAlib source, including LineFit, is provided under the **Apache License, Version 2.0**. SoFT and SoFTg are bundled under **GPLv3**. The combined package metadata records **`Apache-2.0 AND GPL-3.0-only`**, representing both sets of obligations.

The repository’s [third-party notices](https://github.com/WaLSAteam/WaLSAlib/blob/main/THIRD_PARTY_NOTICES.md) describe attribution, source snapshots, and runtime adaptations. Retain the applicable notices and corresponding source when redistributing the combined package as described there.

### Native-code license

??? note "Apache License, Version 2.0 — repository text"

    {{ license_text }}

### Bundled components

- [SoFT source and license](https://github.com/WaLSAteam/WaLSAlib/tree/main/vendor/SoFT)
- [SoFTg source and license](https://github.com/WaLSAteam/WaLSAlib/tree/main/vendor/SoFTg)

Dependency packages, observational datasets, and user-supplied weights retain their own licenses. Follow the notebook-specific notices before reusing publication figures.

---

## Documentation

This documentation is generated with [MkDocs](https://www.mkdocs.org) from Markdown sources. Its site design reuses the customised [Material for MkDocs](https://github.com/squidfunk/mkdocs-material) theme from [WaLSAtools](https://github.com/WaLSAteam/WaLSAtools).

MkDocs is developed by Tom Christie and contributors. Material for MkDocs is developed by Martin Donath and contributors. Their original notices are retained in the bundled theme and the documentation tooling licenses.

The WaLSAlib logo is the library’s existing artwork. The LineFit worked-example images and source are extracted from the repository notebooks, and the SoFT example is attributed to its upstream authors.

??? note "Material for MkDocs — retained license notice"

    {{ material_license }}

[Example provenance records](../examples/source/linefit-provenance.json) identify the original notebook files and extracted source/image hashes.
