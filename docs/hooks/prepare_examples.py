# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0

"""Extract scientific notebook source/outputs, or verify existing extracts.

Usage from the repository root:
    python docs/hooks/prepare_examples.py
    python docs/hooks/prepare_examples.py --check
No notebook code is executed.
"""
from pathlib import Path
import base64
import hashlib
import json
import sys

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "docs/examples/source"
IMAGES = ROOT / "docs/images/examples"
MANIFEST = SOURCE / "linefit-provenance.json"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def _prepare_group(manifest, notebook_directory, check=False):
    current = json.loads(manifest.read_text(encoding="utf-8"))
    updated = {}
    mismatches = []
    pending = {}

    def compare_or_write(path, data):
        if path.exists() and path.read_bytes() == data:
            return
        mismatches.append(str(path.relative_to(ROOT)))
        pending[path] = data

    for name, old in current.items():
        path = notebook_directory / name
        raw = path.read_bytes()
        notebook = json.loads(raw)
        failed = [i + 1 for i, cell in enumerate(notebook["cells"])
                  if any(output.get("output_type") == "error" for output in cell.get("outputs", []))]
        if failed:
            raise RuntimeError(
                f"{name} contains saved errors in cells {failed}. Select the environment "
                "where the local WaLSAlib is installed, restart the kernel, run all cells "
                "in order and save the notebook. Then run python docs/hooks/prepare_examples.py."
            )
        source = Path(old["source"])
        source_data = raw
        if source.suffix == ".py":
            code = "\n\n".join("".join(cell["source"]) for cell in notebook["cells"]
                                  if cell["cell_type"] == "code").rstrip() + "\n"
            source_data = code.encode()
            compare_or_write(SOURCE / source.name, source_data)
        notices = "\n\n".join("".join(c["source"]) for c in notebook["cells"] if c["cell_type"] == "markdown") + "\n"
        compare_or_write(SOURCE / (source.stem + "-notices.md"), notices.encode())
        images = {}
        for cell in notebook["cells"]:
            for output in cell.get("outputs", []):
                png = output.get("data", {}).get("image/png")
                if png:
                    if isinstance(png, list):
                        png = "".join(png)
                    data = base64.b64decode(png)
                    filename = source.stem + f"-{len(images) + 1}.png"
                    compare_or_write(IMAGES / filename, data)
                    images[filename] = digest(data)
        if images.keys() != old["images"].keys():
            raise RuntimeError(
                f"{name} has {len(images)} saved PNG figures; {len(old['images'])} are expected. "
                "Run all notebook cells successfully and save, then run "
                "python docs/hooks/prepare_examples.py. If figures were deliberately added "
                "or removed, update the example page and its figure manifest together."
            )
        updated[name] = {"notebook_sha256": digest(raw), "source": old["source"], "source_sha256": digest(source_data), "images": images}
        if "upstream" in old:
            updated[name]["upstream"] = old["upstream"]
        if "data_sha256" in old:
            hashes = {relative: digest((ROOT / relative).read_bytes()) for relative in old["data_sha256"]}
            updated[name]["data_sha256"] = hashes
    compare_or_write(manifest, (json.dumps(updated, indent=2) + "\n").encode())
    if check and mismatches:
        raise RuntimeError("Stale notebook extracts: " + ", ".join(mismatches) + ". Run python docs/hooks/prepare_examples.py and review the changes.")
    if not check:
        for path, data in pending.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
    return mismatches


def prepare(check=False):
    groups = [
        (MANIFEST, ROOT / "examples/LineFit_Frontiers"),
        (SOURCE / "brightpoints-provenance.json", ROOT / "examples/BrightPoints"),
        (SOURCE / "boundary-provenance.json", ROOT / "examples/ConvexHull_SolarPore"),
        (SOURCE / "soft-notebooks-provenance.json", ROOT / "examples/SoFT"),
    ]
    changes = []
    for manifest, directory in groups:
        changes.extend(_prepare_group(manifest, directory, check=check))
    return changes


if __name__ == "__main__":
    changes = prepare(check="--check" in sys.argv)
    print("Notebook extracts verified." if not changes else "Updated " + ", ".join(changes))
