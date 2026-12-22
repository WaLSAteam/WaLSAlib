# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0

"""Generate explicit reference markers from source without importing the library."""
from pathlib import Path
import ast
import html
import json
import re

ROOT = Path(__file__).resolve().parents[2]
OBJECTS = {
    **{f"ConvexHull.{name}": ("WaLSA_ConvexHull.py", name) for name in (
        "get_convex_hull", "get_bdry_parameters", "extract_boundary", "ellipse_eccentricity",
        "modal_assurance_criterion", "eigenspace_agreement",
    )},
    "ConvexHull.analyse_image": ("WaLSA_ConvexHull.py", "WaLSA_ConvexHull"),
    **{f"ConvexHull.{name}": ("WaLSA_Eigenfunctions.py", name) for name in (
        "raster_outline", "make_eigenfunction_grid", "solve_eigenfunctions", "compare_eigenfunctions",
    )},
    "PoreBoundary.extract_boundary": ("WaLSA_ConvexHull.py", "extract_boundary"),
    **{f"PoreBoundary.{name}": ("WaLSA_PoreBoundary.py", name) for name in (
        "CoreTrackingConfig", "BoundaryConfig", "normalise_intensity", "local_core_contrast",
        "segment", "segment_sequence", "radial_signal", "boundary_movie",
    )},
    **{f"BrightPoints.{name}": (f"brightpoints/{module}.py", name) for module, names in {
        "detection": ["DetectionConfig", "detect_frame", "detect_sequence"],
        "linking": ["LinkConfig", "link_sequence"],
        "association": ["AssociationConfig", "select_counterpart", "associate_many"],
        "api": ["TrackingResult", "analyse"],
    }.items() for name in names},
    "LineFit": ("linefit/WaLSA_LineFit.py", "WaLSA_LineFit"),
    **{n: ("linefit/WaLSA_LineFit.py", n) for n in ("voigt", "asymmetric_voigt", "coarse_centers_closepair_safe")},
    **{f"SoFT.{n}": ("_vendor/soft/soft.py", n) for n in ("detection", "identification", "track_all", "associate", "tabulation_parallel")},
    **{f"SoFTg.{n}": ("_vendor/softg/granule_detection_lib.py", n) for n in ("segment_solar_granules", "remove_bright_points", "dynamic_threshold", "clean_lane_mask")},
    "SoFTg.UNetPlusPlus": ("_vendor/softg/model.py", "UNetPlusPlus"),
    "SoFTg.load_trained_model": ("_vendor/softg/predict.py", "load_trained_model"),
    "SoFTg.run_inference": ("_vendor/softg/predict.py", "run_inference"),
}
NOTES = {
    "noise_sigma": "Gaussian measurement smoothing standard deviation in pixels.",
    "local_background_radius": "Per-peak quadratic background sampling radius in pixels; None selects it automatically.",
    "marker_sigma": "Optional finer Gaussian marker smoothing in pixels.",
    "background_sigma": "Broad Gaussian background scale in pixels.",
    "background_kind": "Gaussian or boxcar background estimator.",
    "background_width": "Odd boxcar width in pixels.",
    "seed_score": "Minimum dimensionless local contrast score; not photon-noise significance.",
    "prominence_noise": "Peak prominence in units of the robust noise estimate.",
    "minimum_separation": "Minimum marker spacing in pixels.",
    "core_fraction": "Fraction of residual peak defining the connected core within its basin.",
    "maximum_aspect": "Upper residual-weighted core aspect ratio for strict detections.",
    "minimum_curvature_ratio": "Minimum Hessian eigenvalue magnitude ratio for a compact peak.",
    "scales": "Increasing Gaussian curvature scales in pixels.",
    "max_step": "Displacement gate in pixels per median cadence, or per frame without times.",
    "max_gap": "Maximum missing-frame count for proposed endpoint links.",
    "max_gap_seconds": "Optional maximum elapsed physical time between linked endpoints.",
    "margin": "Uniqueness margin in association cost; not a probability.",
    "prediction_gate": "Maximum endpoint prediction error in pixels.",
    "appearance_weight": "Weight of residual-peak log-ratio changes in link costs.",
    "gap_penalty": "Cost penalty per missing frame.",
    "max_offset_px": "Counterpart centre separation gate in full-field pixels.",
    "max_area_ratio": "Symmetric area-ratio limit and its reciprocal.",
    "large_height_separation": "Double position/area gates when independently justified; infers no height.",
    "max_step_px": "Counterpart path continuity gate in pixels.",
    "ambiguity_margin": "Minimum complete-path cost margin for an unambiguous counterpart.",
    "missing_cost": "Path cost assigned to a missing counterpart.",
    "allow_elongated_review": "Allow qualified elongated counterparts with a shape-caution flag.",
    "maximum_review_aspect": "Aspect limit for review-only elongated counterparts.",
    "cube": "A (y, x) image or a (time, y, x) intensity cube. Analyse each diagnostic separately.",
    "times_s": "Finite, strictly increasing exposure times in seconds; one per frame.",
    "pixel_size_km": "Positive scalar or (dx, dy) sampling in km/pixel.",
    "origin": "Full-field (x0, y0) offset of the cutout's first pixel.",
    "valid_mask": "Boolean mask in image or cube shape; True marks valid samples.",
    "detection": "DetectionConfig for the selected intensity diagnostic.",
    "linking": "LinkConfig for temporal association and gaps.",
    "max_velocity_interval_s": "Optional maximum physical interval for a velocity estimate.",
    "temporal_refinement": "Check potential blends against consecutive observations on both sides of a candidate. Requires at least three frames.",
    "area_ratio": "Inspect a core when its area reaches this multiple of the neighbouring median area. Must be greater than one.",
    "position_radii": "Inspect a core when its centre differs from the time-interpolated position by at least this many equivalent radii of the neighbouring median area. Must be positive.",
    "min_dip": "Minimum fractional intensity drop from the weaker peak to the saddle between two candidate peaks. Must be strictly between zero and one.",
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



RADIAL_NOTES = {'boundaries': 'One ordered (N, 2) boundary, a sequence of boundaries, a PoreFrame, a BoundaryResult or a '
               'PoreSequence.',
 'n_angles': 'Number of equally spaced angles for one revolution, when angles_rad is omitted.',
 'angles_rad': 'Optional finite increasing angular grid, in radians from positive x towards positive y.',
 'endpoint': 'Include the repeated angle at 2π in the automatic grid.',
 'centre': "'mean_centroid' uses one common mean of polygon centroids; 'frame_centroid' follows each frame; "
           "'mean_vertices' uses equally densified vertices. Alternatively supply (x, y) or one centre per "
           'frame.',
 'spacing': 'Physical coordinate conversion: a positive scalar or (sx, sy) per input coordinate unit. The '
            'default retains pixel units.',
 'method': "'exact' intersects rays with the polygon edges; 'linear' interpolates vertex radii over angle "
           'for a single-valued outline.',
 'multiple': "When a ray intersects more than once, 'raise' flags ambiguity as an error; 'inner' or 'outer' "
             'selects the nearest or farthest intersection (exact only).',
 'densify_points': 'Optional common number of points including closure, adding midpoints to the longest '
                   'edges. mean_vertices defaults to the largest closed vertex count.',
 'times_s': 'Optional finite increasing time samples in seconds; a PoreSequence supplies elapsed times '
            'automatically.',
 'errors': "'raise' stops on an invalid conversion; 'record' preserves its frame with NaN radii and an "
           'explanatory message.'}

THRESHOLD_BOUNDARY_NOTES = {
    'image': 'Two-dimensional intensity image, indexed [y, x].',
    'threshold': 'Intensity level in the same units as the image; None estimates the level from its histogram.',
    'method': 'Automatic threshold method: met (minimum error) or otsu.',
    'bins': 'Histogram bin count, bin edges or automatic bin-width rule.',
    'bin_width': 'Optional explicit histogram bin width in intensity units.',
    'histogram': 'Histogram construction method.',
    'threshold_location': 'Position within the histogram bin used for the threshold.',
    'foreground': 'Choose dark for intensities below the threshold or bright for intensities above it.',
    'selection': 'Choose largest area, longest contour or maximum overlap with the previous mask.',
    'seed': 'Optional integer (x, y) pixel inside the target feature.',
    'previous_mask': 'Boolean mask of the preceding feature for overlap selection.',
    'roi': 'Optional Boolean mask of the region in which to trace the contour.',
    'histogram_mask': 'Optional Boolean mask for threshold estimation only.',
    'min_area': 'Minimum polygon area in pixels squared.',
    'contour': 'Trace the interpolated intensity level or the thresholded binary mask.',
    'centroid': 'Use intensity weighting, geometric polygon area or binary pixel centres.',
}

PORE_BOUNDARY_NOTES = {
    'core_boxes': 'Inclusive (xmin, xmax, ymin, ymax) core search boxes; target first, then neighbours.',
    'roi': '(x_start, x_stop, y_start, y_stop) region with exclusive stops; None uses the full image.',
    'contrast': "'percentile' for percentile scaling and a CDF blend; 'local' for a core-relative background plane.",
    'percentiles': 'Lower and upper frame intensity percentiles used for normalisation.',
    'equalisation_weight': 'Histogram-equalised fraction of the driving intensity; percentile mode only.',
    'sigma_px': 'Gaussian smoothing of the driving intensity, in native pixels.',
    'partition_sigma_px': 'Gaussian smoothing for core markers and watershed, in native pixels.',
    'upscale': 'Refined contour samples per native pixel interval.',
    'iterations': 'Even number of Chan–Vese evolution iterations.',
    'smoothing': 'Morphological smoothing operations per evolution iteration.',
    'lambda_inside': 'Weight of the inside-region squared intensity error; the outside-region weight is one.',
    'annulus_px': 'Inner and outer radii of the local background-plane annulus, in native pixels.',
    'core_radius_px': 'Radius used for the median core intensity deficit, in native pixels.',
    'core_threshold': 'Initial core: J < this value in local mode.',
    'core_support': 'Allowed intensity support: J <= this value in local mode.',
    'temporal_strength': 'Relative neighbour weight in symmetric updates; zero disables those updates.',
    'temporal_band_px': 'Maximum temporal adjustment envelope, in native pixels.',
    'registration_max_px': 'Maximum accepted registration shift per coordinate, in native pixels.',
    'registration_min_correlation': 'Minimum aligned-image correlation for a temporal neighbour.',
    'hole_policy': "Choose 'reject' for a simply connected mask or 'outer' to measure its enclosing outline and flag internal holes.",
    'registration_roi': 'Optional registration crop (x_start, x_stop, y_start, y_stop) with exclusive stops.',
    'temporal_mask_source': "Use the 'segmentation' mask or rasterised 'outer' outline for symmetric updates.",
    'temporal_method': "Choose symmetric neighbour updates or 'propagate' for registered evolution from the preceding contour.",
    'core_tracking': 'CoreTrackingConfig specifying persistent core templates; required for propagated contours.',
    'marker_radius_px': 'Radius of circular tracked core markers in native pixels.',
    'update_iterations': 'Even number of Chan–Vese iterations for each propagated update.',
    'refit_area_departures': 'Enable current-image refits of isolated departures from the running median area.',
    'refit_window': 'Odd number of frames in the local median and refit neighbourhood.',
    'refit_area_fraction': 'Fractional area departure triggering a local refit.',
    'refit_min_improvement': 'Minimum reduction in fractional area departure required to accept a refit.',
    'refit_min_neighbours': 'Minimum number of registered neighbours without an area departure for a refit.',
    'centres': 'Reference-frame core centres in native (x, y) pixels, target first.',
    'patch_half_widths': 'Half-width of each square intensity template, one per core.',
    'search_radius': 'Maximum displacement of template centres from the reference, in pixels.',
    'median_window': 'Odd temporal median window for tracked template positions.',
    'displacement_penalty': 'Nonnegative quadratic penalty on template displacement.',
    'area_step_fraction': 'Relative adjacent-frame area change that flags both frames for inspection.',
    'min_area_px2': 'Minimum polygon area before a small-area flag is added; native pixel squared.',
    'image': 'Finite two-dimensional intensity image, indexed [y, x].',
    'centre': 'Dark-core centre as (x, y), in native pixels.',
    'config': 'BoundaryConfig with target and neighbour boxes and the selected contrast method.',
    'cube': 'Three-dimensional intensity sequence; the default order is (time, y, x).',
    'time_axis': 'Axis indexing frames in the supplied cube.',
    'cadence_s': 'Positive, constant time between frames, in seconds.',
    'temporal': 'Apply registered contour regularisation. False disables contour updates; template tracking may still use a temporal median.',
    'errors': "'raise' stops on a failed frame; 'record' preserves it as a gap with an explanatory message.",
    'progress': 'Optional callback receiving (completed_frames, total_frames).',
    'result': 'PoreSequence measured from the supplied image sequence.',
    'filename': 'Output .gif or .mp4 path; MP4 export requires FFmpeg.',
    'fps': 'Positive movie frame rate in frames per second.',
    'every': 'Plot every nth frame without changing the saved measurement sequence.',
    'limits': 'Display intensity range (lower, upper); None uses the first finite frame’s 1st/99th percentiles.',
    'cmap': 'Matplotlib colour map for displaying the observations.',
    'show_hull': 'Overlay the convex hull for display; the measured boundary is unchanged.',
    'dpi': 'Movie figure resolution in dots per inch.',
}



def code(value):
    return "<code>" + html.escape(value).replace("|", "&#124;") + "</code>"


def render_api(name):
    relative, object_name = OBJECTS[name]
    path = ROOT / "src/WaLSAlib" / relative
    tree = ast.parse(path.read_text(encoding="utf-8"))
    node = next(n for n in tree.body if isinstance(n, (ast.FunctionDef, ast.ClassDef)) and n.name == object_name)
    source_line = node.lineno
    if isinstance(node, ast.ClassDef):
        constructor = next((n for n in node.body if isinstance(n, ast.FunctionDef) and n.name == "__init__"), None)
        if constructor is None:
            fields = [n for n in node.body if isinstance(n, ast.AnnAssign) and isinstance(n.target, ast.Name)]
            args = ast.arguments(posonlyargs=[], args=[ast.arg(arg=n.target.id, annotation=n.annotation) for n in fields],
                                 vararg=None, kwonlyargs=[], kw_defaults=[], kwarg=None,
                                 defaults=[n.value for n in fields if n.value is not None])
            node = ast.FunctionDef(name=object_name, args=args, body=[], decorator_list=[])
        else:
            node = constructor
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
        if name == "PoreBoundary.radial_signal":
            notes = RADIAL_NOTES
        elif name in {"PoreBoundary.extract_boundary", "ConvexHull.extract_boundary"}:
            notes = THRESHOLD_BOUNDARY_NOTES
        elif name == "ConvexHull.ellipse_eccentricity":
            notes = {"boundary": "Ordered (x, y) contour samples.",
                     "spacing": "Coordinate scale factors (sx, sy) applied before fitting.",
                     "include_closing_sample": "Retain the weight of an explicitly repeated closing sample."}
        elif name == "ConvexHull.raster_outline":
            notes = {"mask": "Binary feature mask; True means feature.",
                     "upscale": "Integer enlargement factor using cubic convolution."}
        else:
            notes = PORE_BOUNDARY_NOTES if name.startswith("PoreBoundary.") else NOTES
        note = notes.get(arg.arg, "See the module guide and source for its role.")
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


def project_version():
    text = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    project = text.split("[project]", 1)[1].split("\n[", 1)[0]
    return re.search(r'^version\s*=\s*"([^"]+)"', project, re.M).group(1)


def on_config(config):
    config.extra["library_version"] = project_version()
    return config


def on_pre_build(config):
    import runpy
    runpy.run_path(str(ROOT / "docs/hooks/prepare_examples.py"))["prepare"](check=True)



EXAMPLE_GROUPS = (
    ("linefit-provenance.json", "LineFit_Frontiers"),
    ("brightpoints-provenance.json", "BrightPoints"),
    ("boundary-provenance.json", "ConvexHull_SolarPore"),
    ("soft-notebooks-provenance.json", "SoFT"),
)


def on_files(files, config):
    """Serve notebook downloads from their original example folders."""
    from mkdocs.structure.files import File
    for manifest_name, directory in EXAMPLE_GROUPS:
        entries = json.loads((ROOT / "docs/examples/source" / manifest_name).read_text(encoding="utf-8"))
        for name, entry in entries.items():
            files.append(File.generated(
                config, "examples/source/" + str(Path(entry["source"]).with_suffix(".ipynb")),
                abs_src_path=str(ROOT / "examples" / directory / name),
            ))
    return files


def on_page_markdown(markdown, page, config, files):
    import textwrap
    manifest = {}
    for name, _ in EXAMPLE_GROUPS:
        entries = json.loads((ROOT / "docs/examples/source" / name).read_text(encoding="utf-8"))
        if manifest.keys() & entries.keys():
            raise ValueError("Notebook names must be distinct across example provenance records")
        manifest.update(entries)

    def replace(match):
        token = (match.group("block") or match.group("inline")).strip()
        if token.startswith("api:"):
            result = render_api(token[4:])
        elif token.startswith("notebook:") or token.startswith("notices:"):
            kind, name = token.split(":", 1)
            filename = manifest[name]["source"]
            if kind == "notices":
                filename = Path(filename).stem + "-notices.md"
                result = (ROOT / "docs/examples/source" / filename).read_text(encoding="utf-8").rstrip()
                if name in {"Sunrise_I_tracking.ipynb", "Synthetic_bright_point_recovery.ipynb"}:
                    result = result.replace("](data/", "](https://github.com/WaLSAteam/WaLSAlib/blob/main/examples/BrightPoints/data/")
                if name in {"Synthetic_boundaries.ipynb", "Observed_pore_frames.ipynb", "Figure2_Gband_eigenfunctions.ipynb"}:
                    result = result.replace("](data/", "](https://github.com/WaLSAteam/WaLSAlib/blob/main/examples/ConvexHull_SolarPore/data/")
                if name == "Basic_tracking.ipynb":
                    result = result.replace("](../../docs/", "](https://github.com/WaLSAteam/WaLSAlib/blob/main/docs/")
            else:
                download = files.get_file_from_path("examples/source/" + str(Path(filename).with_suffix(".ipynb")))
                notebook = json.loads(Path(download.abs_src_path).read_text(encoding="utf-8"))
                result = "\n\n".join("```python\n" + "".join(cell["source"]).rstrip() + "\n```" for cell in notebook["cells"] if cell["cell_type"] == "code")
        elif token == "license_text":
            result = "```text\n" + (ROOT / "LICENSE").read_text(encoding="utf-8").rstrip() + "\n```"
        elif token == "material_license":
            result = "```text\n" + (ROOT / "docs/theme/LICENSE").read_text(encoding="utf-8").rstrip() + "\n```"
        elif token == "version":
            result = project_version()
        elif token == "upstream_versions":
            result = upstream_versions()
        elif token == "changelog":
            result = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8").rstrip()
        else:
            raise ValueError(f"Unknown documentation marker: {token}")
        return textwrap.indent(result, match.group("indent") or "") if match.group("block") else result

    pattern = r"(?m)^(?P<indent>[ \t]*)\{\{\s*(?P<block>(?:notebook|notices):[^{}]+?|license_text|material_license)\s*\}\}[ \t]*$|\{\{\s*(?P<inline>api:[^{}]+?|version|upstream_versions|changelog)\s*\}\}"
    markdown = re.sub(pattern, replace, markdown)
    if page.file.src_uri == "upstream.md":
        markdown = markdown.replace("../THIRD_PARTY_NOTICES.md", "https://github.com/WaLSAteam/WaLSAlib/blob/main/THIRD_PARTY_NOTICES.md")
        markdown = markdown.replace("# Upstream components\n", "# Upstream components\n\n" + upstream_versions() + "\n", 1)
    return markdown
