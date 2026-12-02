"""Extract original LineFit notebook source/outputs, or verify existing extracts.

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


def prepare(check=False):
    current = json.loads(MANIFEST.read_text(encoding="utf-8"))
    updated = {}
    mismatches = []

    def compare_or_write(path, data):
        if path.exists() and path.read_bytes() == data:
            return
        mismatches.append(str(path.relative_to(ROOT)))
        if not check:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)

    for name, old in current.items():
        path = ROOT / "examples/LineFit_Frontiers" / name
        raw = path.read_bytes()
        notebook = json.loads(raw)
        code = "\n\n".join("".join(c["source"]) for c in notebook["cells"] if c["cell_type"] == "code").rstrip() + "\n"
        notices = "\n\n".join("".join(c["source"]) for c in notebook["cells"] if c["cell_type"] == "markdown") + "\n"
        compare_or_write(SOURCE / old["source"], code.encode())
        compare_or_write(SOURCE / old["source"].replace(".py", "-notices.md"), notices.encode())
        images = {}
        for cell in notebook["cells"]:
            for output in cell.get("outputs", []):
                png = output.get("data", {}).get("image/png")
                if png:
                    if isinstance(png, list):
                        png = "".join(png)
                    data = base64.b64decode(png)
                    filename = old["source"].replace(".py", f"-{len(images) + 1}.png")
                    compare_or_write(IMAGES / filename, data)
                    images[filename] = digest(data)
        if images.keys() != old["images"].keys():
            raise RuntimeError(f"Saved figure count changed in {name}; review its Markdown example page before refreshing extracts.")
        updated[name] = {"notebook_sha256": digest(raw), "source": old["source"], "source_sha256": digest(code.encode()), "images": images}
    compare_or_write(MANIFEST, (json.dumps(updated, indent=2) + "\n").encode())
    if check and mismatches:
        raise RuntimeError("Stale notebook extracts: " + ", ".join(mismatches) + ". Run python docs/hooks/prepare_examples.py and review the changes.")
    return mismatches


if __name__ == "__main__":
    changes = prepare(check="--check" in sys.argv)
    print("Notebook extracts verified." if not changes else "Updated " + ", ".join(changes))
