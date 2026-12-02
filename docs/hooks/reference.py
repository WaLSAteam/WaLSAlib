"""Generate explicit reference markers from source without importing the library."""
from pathlib import Path
import ast
import html
import json
import re

ROOT = Path(__file__).resolve().parents[2]
OBJECTS = {
    "LineFit": ("linefit/WaLSA_LineFit.py", "WaLSA_LineFit"),
    **{n: ("linefit/WaLSA_LineFit.py", n) for n in ("voigt", "asymmetric_voigt", "coarse_centers_closepair_safe")},
    **{f"SoFT.{n}": ("_vendor/soft/soft.py", n) for n in ("detection", "identification", "track_all", "associate", "tabulation_parallel")},
    **{f"SoFTg.{n}": ("_vendor/softg/granule_detection_lib.py", n) for n in ("segment_solar_granules", "remove_bright_points", "dynamic_threshold", "clean_lane_mask")},
    "SoFTg.UNetPlusPlus": ("_vendor/softg/model.py", "UNetPlusPlus"),
    "SoFTg.load_trained_model": ("_vendor/softg/predict.py", "load_trained_model"),
    "SoFTg.run_inference": ("_vendor/softg/predict.py", "run_inference"),
}
NOTES = {
    "spectra": "One spectrum or stack; wavelength is the last dimension.",
    "wavelengths": "Wavelength axis in nm.",
    "refwavelength": "One reference wavelength in nm per line.",
    "element": "One label per line.",
    "pixel": "Sample-row selection; unprocessed rows retain NaN outputs.",
    "fit_func": "Model name: voigt or asymmetric_voigt.",
    "window_size": "Baseline spectral half-window in bins.",
    "per_line_window_size": "One baseline half-window in bins per line.",
    "per_line_min_halfwin": "Minimum allowed half-windows in bins.",
    "per_line_max_halfwin": "Maximum allowed half-windows in bins.",
    "close_pairs": "Zero-based pairs of requested line indices.",
    "reversal_lines": "Zero-based indices to examine for split cores.",
    "init_centres_nm": "Initial line-centre estimates in nm.",
    "max_center_shift_nm": "Initial local search limit from reference, in nm.",
    "num_iterations": "Maximum fitting/refinement iterations.",
    "smoothing_window": "Boxcar width in spectral samples.",
    "return_vlos_intensity": "Return velocity and intensity arrays when true.",
    "write_csv": "Write parameters in the current working directory.",
    "save_fitted_spectra": "Collect fitted segments; FITS writing also needs write_csv=True.",
    "silent": "Suppress routine progress output.",
    "datapath": "Working-directory path including trailing separator.",
    "l_thr": "Threshold in source-image units; also used in centroid weights.",
    "sign": "Implemented choices: pos, neg, both.",
    "min_size": "Minimum feature/component size in pixels.",
    "dx": "km/pixel for velocities in km/s.",
    "dt": "Seconds/frame for velocities in km/s.",
    "minliftime": "Minimum lifetime in frames (upstream spelling).",
    "separation": "Allow multiple seeds within a connected component.",
    "doppler": "Read matching maps from 00b-doppler/.",
    "cores": "Worker count.",
    "plate_scale": "Positive spatial sampling in km/pixel.",
    "sample_img": "Two-dimensional intensity image.",
    "lane_width_km": "Lane-width scale for morphology, in km.",
    "bp_size_km": "Bright-point scale, in km.",
    "granule_size_km": "Granule scale for the local threshold, in km.",
    "tile_size": "Tile side length in pixels.",
    "overlap": "Tile overlap in pixels.",
    "threshold": "Prediction probability threshold.",
    "model_path": "Path to architecture-compatible weights.",
    "device": "PyTorch device supplied by the caller.",
    "preprocess": "Enable enhancement; stacking/normalisation still apply if false.",
}
# Additional argument descriptions stay explicit, while defaults remain sourced.
NOTES.update({
    "date_identifier": "Filename token; uses data when omitted during CSV writing.",
    "plot_result": "Plot diagnostics for the selected spectrum.",
    "alpha_init": "Initial asymmetry parameter.",
    "red_asymmetry": "Apply (1 + alpha) width scaling to the red wing when true, otherwise the blue wing.",
    "adaptive_window": "Enable adaptive selection of each first-iteration fit window.",
    "use_coarse_centers": "Use close-pair-aware coarse initial localisation.",
    "coarse_search_half_win": "Half-width of the coarse search interval in bins.",
    "coarse_smooth": "Coarse localisation smoothing width in bins.",
    "coarse_peak_distance": "Minimum coarse peak separation in bins.",
    "coarse_height_rel": "Relative peak-height threshold in coarse localisation.",
    "coarse_valley_pad_bins": "Padding at the valley dividing close-pair ownership.",
    "reversal_window_floor": "Half-window floor used for declared reversal candidates.",
    "DEBUG_PRINT": "Enable implementation diagnostic printing.",
    "reversal_valley_depth_rel": "Strong reversal minimum relative valley depth.",
    "reversal_peak_min_rel": "Strong reversal minimum relative peak strength.",
    "reversal_peak_balance_rel": "Strong reversal minimum weaker/stronger peak ratio.",
    "reversal_weak_valley_depth_rel": "Weak reversal minimum relative valley depth.",
    "reversal_weak_peak_min_rel": "Weak reversal minimum relative peak strength.",
    "reversal_weak_balance_rel": "Weak reversal minimum peak-balance ratio.",
    "reversal_weak_sep_min_bins": "Weak reversal minimum peak spacing in bins.",
    "allow_shrink_below_base": "Permit adaptive shrinkage below the baseline half-window.",
    "max_expand_bins": "Maximum ordinary adaptive expansion beyond baseline, in bins.",
    "max_expand_factor": "Multiplicative cap on ordinary adaptive expansion.",
    "depth_min_for_expand": "Minimum local depression for width-based expansion.",
    "frac_for_width": "Depression fraction used in estimating absorption width.",
    "reject_expand_if_secondary_peak": "Guard against expansion toward a secondary peak.",
    "secondary_peak_rel": "Relative strength defining a secondary peak for the guard.",
    "emission_rel_min": "Minimum local emission-proxy strength for expansion.",
    "emission_frac_for_width": "Emission-proxy fraction used for width estimation.",
    "emission_margin_bins": "Additional margin for emission-proxy width, in bins.",
    "emission_min_width_bins": "Minimum emission-proxy width in bins.",
    "emission_expand_bins": "Additive emission-driven expansion cap, in bins.",
    "emission_expand_factor": "Multiplicative emission-driven expansion cap.",
    "huge_emission_rel_thr": "Relative metric threshold for the rare reversal override.",
    "huge_emission_force_max": "Allow the override to force the maximum window.",
    "wl": "Wavelength samples in nm.",
    "I": "Input intensity spectrum.",
    "lambda0_nm": "Expected line centres in nm.",
    "search_half_win": "Search half-width in bins.",
    "smooth": "Smoothing width in bins.",
    "peak_distance": "Minimum peak spacing in bins.",
    "height_rel": "Relative peak-height threshold.",
    "valley_pad_bins": "Valley ownership padding in bins.",
    "x": "Wavelength coordinates in nm.",
    "A0": "Baseline in normalised inverted intensity space.",
    "A": "Profile amplitude in inverted intensity space.",
    "x0": "Profile centre in nm.",
    "sigma": "Gaussian width parameter in the built-in profile.",
    "gamma": "Lorentzian width parameter in the built-in profile.",
    "sigma_blue": "Base blue-wing Gaussian width parameter.",
    "gamma_blue": "Base blue-wing Lorentzian width parameter.",
    "alpha": "Wing asymmetry factor.",
    "img": "Two-dimensional input image.",
    "labels": "Signed integer feature-label image; zero is background.",
    "verbose": "Print additional workflow diagnostics.",
    "number_of_workers": "Worker count for association.",
    "files": "Ordered associated-label FITS paths.",
    "filesB": "Corresponding ordered source-image FITS paths.",
    "mb": "Optional parent progress bar.",
    "k": "Dynamic local-threshold parameter.",
    "reconnect_ratio": "Morphological lane-reconnection control.",
    "lane_intensity_fraction": "Intensity fraction in the watershed stage.",
    "binary_mask": "Binary lane-mask input.",
    "n_channels": "Number of input image channels.",
    "n_classes": "Number of output classes.",
    "bilinear": "Requested upsampling option; the current UNet++ uses bilinear dense upsampling internally.",
    "scale": "Network filter-channel downscaling factor.",
    "dropout": "Enable dropout in convolution blocks.",
    "input_path": "Path to one FITS or NPY input file.",
    "model": "Compatible PyTorch segmentation model.",
    "output_dir": "Directory for saved prediction masks.",
})



def code(value):
    return "<code>" + html.escape(value).replace("|", "&#124;") + "</code>"


def render_api(name):
    relative, object_name = OBJECTS[name]
    path = ROOT / "src/WaLSAlib" / relative
    tree = ast.parse(path.read_text(encoding="utf-8"))
    node = next(n for n in tree.body if isinstance(n, (ast.FunctionDef, ast.ClassDef)) and n.name == object_name)
    source_line = node.lineno
    if isinstance(node, ast.ClassDef):
        node = next(n for n in node.body if isinstance(n, ast.FunctionDef) and n.name == "__init__")
    args = node.args
    positional = [*args.posonlyargs, *args.args]
    defaults = [None] * (len(positional) - len(args.defaults)) + list(args.defaults)
    pairs = list(zip(positional, defaults)) + list(zip(args.kwonlyargs, args.kw_defaults))
    pairs = [(arg, default) for arg, default in pairs if arg.arg != "self"]
    signature = ast.unparse(args)
    if signature.startswith("self, "):
        signature = signature[6:]
    lines = ["??? note \"Complete source signature\"", "", "    ```python", f"    {name}({signature})", "    ```", "", "| Parameter | Default | Annotation / meaning |", "| --- | --- | --- |"]
    for arg, default in pairs:
        value = "Required" if default is None else code(ast.unparse(default))
        annotation = code(ast.unparse(arg.annotation)) + " — " if arg.annotation is not None else ""
        note = NOTES.get(arg.arg, "See the module guide and source for its role.")
        lines.append(f"| {code(arg.arg)} | {value} | {annotation}{note} |")
    url = f"https://github.com/WaLSAteam/WaLSAlib/blob/main/src/WaLSAlib/{relative}#L{source_line}"
    lines += ["", f"[View implementation]({url}) · Parameters and defaults generated from this checkout.", ""]
    return "\n".join(lines)


def upstream_versions():
    components = json.loads((ROOT / "vendor/upstream-lock.json").read_text(encoding="utf-8"))["components"]
    lines = ["| Component | Bundled commit |", "| --- | --- |"]
    for name, component in components.items():
        repo = component["repository"].removesuffix(".git")
        sha = component["commit"]
        lines.append(f"| {name} | [`{sha[:12]}`]({repo}/commit/{sha}) |")
    return "\n".join(lines)


def on_pre_build(config):
    import runpy
    import hashlib
    runpy.run_path(str(ROOT / "docs/hooks/prepare_examples.py"))["prepare"](check=True)
    provenance = json.loads((ROOT / "docs/examples/source/soft-provenance.json").read_text(encoding="utf-8"))
    for key, name in [("original_sha256", "soft-basic-original.py"), ("adapted_sha256", "soft-basic-usage.py")]:
        actual = hashlib.sha256((ROOT / "docs/examples/source" / name).read_bytes()).hexdigest()
        if actual != provenance[key]:
            raise RuntimeError(f"SoFT example provenance mismatch: {name}")


def on_page_markdown(markdown, page, config, files):
    import textwrap
    manifest = json.loads((ROOT / "docs/examples/source/linefit-provenance.json").read_text(encoding="utf-8"))

    def replace(match):
        token = (match.group("block") or match.group("inline")).strip()
        if token.startswith("api:"):
            result = render_api(token[4:])
        elif token.startswith("notebook:") or token.startswith("notices:"):
            kind, name = token.split(":", 1)
            filename = manifest[name]["source"]
            if kind == "notices":
                filename = filename.replace(".py", "-notices.md")
                result = (ROOT / "docs/examples/source" / filename).read_text(encoding="utf-8").rstrip()
            else:
                result = "```python\n" + (ROOT / "docs/examples/source" / filename).read_text(encoding="utf-8").rstrip() + "\n```"
        elif token.startswith("source:"):
            name = token[7:]
            if name != "soft-basic-usage.py":
                raise ValueError(f"Unknown source extract: {name}")
            result = "```python\n" + (ROOT / "docs/examples/source" / name).read_text(encoding="utf-8").rstrip() + "\n```"
        elif token == "license_text":
            result = "```text\n" + (ROOT / "LICENSE").read_text(encoding="utf-8").rstrip() + "\n```"
        elif token == "material_license":
            result = "```text\n" + (ROOT / "docs/theme/LICENSE").read_text(encoding="utf-8").rstrip() + "\n```"
        elif token == "version":
            text = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
            project = text.split("[project]", 1)[1].split("\n[", 1)[0]
            result = re.search(r'^version\s*=\s*"([^"]+)"', project, re.M).group(1)
        elif token == "upstream_versions":
            result = upstream_versions()
        elif token == "changelog":
            result = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8").rstrip()
        else:
            raise ValueError(f"Unknown documentation marker: {token}")
        return textwrap.indent(result, match.group("indent") or "") if match.group("block") else result

    pattern = r"(?m)^(?P<indent>[ \t]*)\{\{\s*(?P<block>(?:notebook|notices|source):[^{}]+?|license_text|material_license)\s*\}\}[ \t]*$|\{\{\s*(?P<inline>api:[^{}]+?|version|upstream_versions|changelog)\s*\}\}"
    markdown = re.sub(pattern, replace, markdown)
    if page.file.src_uri == "upstream.md":
        markdown = markdown.replace("../THIRD_PARTY_NOTICES.md", "https://github.com/WaLSAteam/WaLSAlib/blob/main/THIRD_PARTY_NOTICES.md")
        markdown = markdown.replace("# Upstream components\n", "# Upstream components\n\n" + upstream_versions() + "\n", 1)
    return markdown
