#!/usr/bin/env python3
# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0

"""Inventory and compare complete upstream Git trees without executing their code."""
from __future__ import annotations

import argparse
import ast
import html
import fnmatch
import json
from pathlib import Path, PurePosixPath
import subprocess


def git(repo, *args):
    return subprocess.check_output(["git", *args], cwd=repo, stderr=subprocess.PIPE)


def inventory(repo, commit):
    result = {}
    for record in git(repo, "ls-tree", "-r", "-z", commit).split(b"\0"):
        if record:
            metadata, path = record.split(b"\t", 1)
            mode, kind, oid = metadata.decode().split()
            result[path.decode("utf-8", "surrogateescape")] = {"mode": mode, "type": kind, "oid": oid}
    return result


def categories(path):
    p = PurePosixPath(path.lower())
    name = p.name
    flags = []
    if name.startswith(("license", "licence", "copying", "notice")):
        flags.append("license")
    if (name.startswith(("requirements", "constraints")) or name in {
        "pyproject.toml", "setup.py", "setup.cfg", "pipfile", "pipfile.lock", "poetry.lock",
        "uv.lock", "environment.yml", "environment.yaml", "conda-lock.yml",
        "package.json", "package-lock.json", "cargo.toml", "cargo.lock", "go.mod", "go.sum",
    }):
        flags.append("dependencies")
    if name in {"cmakelists.txt", "makefile", "manifest.in", "meson.build", "dockerfile"} or ".github" in p.parts:
        flags.append("build/workflow")
    if p.suffix in {".py", ".pyi", ".c", ".cpp", ".h", ".f", ".f90", ".m", ".rs", ".jl"}:
        flags.append("source")
    return flags or ["other"]


def python_interface(data):
    if len(data) > 1024 * 1024:
        raise ValueError("Python source exceeds the interface inspection size limit")
    tree = ast.parse(data)
    public = {}
    def visit(nodes, prefix=""):
        for node in nodes:
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                if node.name.startswith("_") and not (prefix and node.name in {"__init__", "__new__", "__call__"}):
                    continue
                key = prefix + node.name
                if isinstance(node, ast.ClassDef):
                    public[key] = ("class", [ast.dump(b, include_attributes=False) for b in node.bases],
                                   [ast.dump(d, include_attributes=False) for d in node.decorator_list])
                    visit(node.body, key + ".")
                else:
                    public[key] = (type(node).__name__, ast.dump(node.args, include_attributes=False),
                                   ast.dump(node.returns, include_attributes=False) if node.returns else None,
                                   [ast.dump(d, include_attributes=False) for d in node.decorator_list])
            elif isinstance(node, (ast.Assign, ast.AnnAssign)):
                targets = node.targets if isinstance(node, ast.Assign) else [node.target]
                if any(isinstance(t, ast.Name) and t.id == "__all__" for t in targets):
                    public[prefix + "__all__"] = ast.dump(node.value, include_attributes=False) if node.value is not None else "unassigned"
    visit(tree.body)
    imports = sorted(ast.dump(n, include_attributes=False) for n in ast.walk(tree)
                     if isinstance(n, (ast.Import, ast.ImportFrom)))
    return {"public": public, "imports": imports}


def structural_history(repo, old_commit, new_commit):
    commits = git(repo, "rev-list", "--reverse", "--topo-order", f"{old_commit}..{new_commit}").decode().splitlines()
    events = []
    for commit in commits:
        parents = git(repo, "show", "-s", "--format=%P", commit).decode().split()
        for parent in parents or [None]:
            if parent:
                raw = git(repo, "diff", "--name-status", "-z", "--no-renames", "--no-ext-diff", "--no-textconv", parent, commit)
            else:
                raw = git(repo, "diff-tree", "--root", "--no-commit-id", "-r", "--name-status", "-z", commit)
            tokens = iter(raw.split(b"\0"))
            for status in tokens:
                if status:
                    path = next(tokens).decode("utf-8", "surrogateescape")
                    if status[:1] in (b"A", b"D", b"T"):
                        events.append({"commit": commit, "parent": parent,
                                       "status": status.decode(), "path": path})
    return commits, events


def compare(repo, config, new_commit):
    old_commit = config["commit"]
    commits, history_events = structural_history(repo, old_commit, new_commit)
    before = inventory(repo, old_commit)
    after = inventory(repo, new_commit)
    selected = set(config["files"])
    changes = []
    tokens = iter(git(repo, "diff", "--name-status", "-z", "--find-renames", "--no-ext-diff", "--no-textconv",
                      old_commit, new_commit).split(b"\0"))
    for raw in tokens:
        if not raw:
            continue
        status = raw.decode("ascii")
        first = next(tokens).decode("utf-8", "surrogateescape")
        second = next(tokens).decode("utf-8", "surrogateescape") if status[0] in "RC" else first
        old_path = None if status[0] == "A" else first
        path = None if status[0] == "D" else second
        flags = sorted(set(categories(first) + categories(second)))
        item = {"status": status, "old_path": old_path, "path": path,
                "bundled": first in selected or second in selected, "categories": flags}
        if (old_path and path and path.endswith(".py") and status[0] != "T"
                and before[old_path]["type"] == after[path]["type"] == "blob"):
            try:
                old_api = python_interface(git(repo, "show", f"{old_commit}:{old_path}"))
                new_api = python_interface(git(repo, "show", f"{new_commit}:{path}"))
                item["interface_changed"] = old_api["public"] != new_api["public"]
                item["imports_changed"] = old_api["imports"] != new_api["imports"]
            except (ValueError, SyntaxError, UnicodeError) as exc:
                item["inspection_error"] = str(exc)
        changes.append(item)
    lines = 0
    binary = 0
    text_suffixes = {".py", ".pyi", ".c", ".cpp", ".h", ".f", ".f90", ".m", ".rs", ".jl",
                     ".md", ".rst", ".txt", ".toml", ".yaml", ".yml", ".json", ".cfg", ".ini", ".sh"}
    paths = {path for change in changes for path in (change["path"], change["old_path"]) if path}
    text_paths = sorted(path for path in paths if PurePosixPath(path.lower()).suffix in text_suffixes
                        or set(categories(path)) & {"license", "dependencies", "build/workflow"})
    stats = git(repo, "diff", "--numstat", "--no-renames", "-z", "--no-ext-diff", "--no-textconv",
                old_commit, new_commit, "--", *text_paths) if text_paths else b""
    for record in stats.split(b"\0"):
        if record:
            added, deleted, _ = record.split(b"\t", 2)
            if added == b"-":
                binary += 1
            else:
                lines += int(added) + int(deleted)
    ancestry = subprocess.run(["git", "merge-base", "--is-ancestor", old_commit, new_commit], cwd=repo,
                              stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    if ancestry.returncode not in (0, 1):
        raise RuntimeError("Cannot determine upstream history ancestry")
    policy = config.get("review_policy", {})
    reasons = []
    if any(fnmatch.fnmatchcase(path, pattern) or fnmatch.fnmatchcase(path, pattern.removeprefix("**/"))
           for change in changes for path in (change["path"], change["old_path"]) if path
           for pattern in policy.get("watch_paths", [])):
        reasons.append("A configured component-specific review path changed")
    if ancestry.returncode == 1:
        reasons.append("Upstream history diverged from the pinned commit")
    if history_events or any(c["status"][0] in "ADRTC" for c in changes):
        reasons.append("Files were added, removed, renamed, copied, or changed type")
    if any(set(c["categories"]) & {"license", "dependencies", "build/workflow"} for c in changes):
        reasons.append("License, dependency, packaging, or workflow declarations changed")
    if any(c.get("interface_changed") or c.get("imports_changed") or c.get("inspection_error") for c in changes):
        reasons.append("Python interfaces or imports changed, or could not be inspected")
    if len(changes) >= policy.get("large_change_files", 20) or lines >= policy.get("large_change_lines", 500):
        reasons.append("Change exceeds the configured review size threshold")
    if any(item["type"] != "blob" or item["mode"] == "120000" for path, item in after.items()
           if any(c["path"] == path for c in changes)):
        reasons.append("A changed path is a submodule or symbolic link")
    missing = sorted(selected - set(after))
    if missing:
        reasons.append("Bundled paths are missing: " + ", ".join(missing))
    repository = config["repository"].removesuffix(".git")
    return {"repository": config["repository"], "ref": config["ref"], "before": old_commit,
            "after": new_commit, "changed": old_commit != new_commit,
            "compare_url": repository + "/compare/" + old_commit + "..." + new_commit,
            "commit_count": len(commits), "commits": commits, "structural_history": history_events,
            "before_inventory": before, "after_inventory": after, "changes": changes,
            "changed_lines": lines, "binary_changes": binary, "unmeasured_paths": sorted(paths - set(text_paths)), "review_reasons": reasons,
            "missing_bundled_paths": missing}


def code(value):
    return "<code>" + html.escape(json.dumps(value, ensure_ascii=True)).replace("|", "&#124;") + "</code>"


def render(report):
    lines = ["# Upstream source review", "", "Validation: " + code(report.get("validation", "not run")), ""]
    for name, component in report["components"].items():
        lines += ["## " + code(name), ""]
        if component.get("error"):
            lines += ["**Inspection failed; source pins were not advanced.**", "", code(component["error"]), ""]
        if "before" not in component:
            continue
        lines += ["Pinned commit: " + code(component["before"]), "", "Candidate commit: " + code(component["after"]), "",
                  "Comparison: " + html.escape(component["compare_url"]), "",
                  f"Commits: {component['commit_count']}; changed paths: {len(component['changes'])}; "
                  f"inspected text line changes: {component['changed_lines']}; binary changes among inspected paths: {component['binary_changes']}; "
                  f"paths without line statistics: {len(component['unmeasured_paths'])}.", ""]
        for reason in component["review_reasons"]:
            lines += ["- **Review required:** " + code(reason)]
        lines += [""]
        for change in component["changes"]:
            path = code(change["path"] or change["old_path"])
            if change["old_path"] and change["path"] and change["old_path"] != change["path"]:
                path = code(change["old_path"]) + " → " + path
            location = "bundled" if change["bundled"] else "outside the selected bundle"
            notes = list(change["categories"])
            if change.get("interface_changed"):
                notes.append("public interface changed")
            if change.get("imports_changed"):
                notes.append("imports changed")
            if change.get("inspection_error"):
                notes.append("interface inspection incomplete")
            lines += [f"- {code(change['status'])} {path} — {location}; {', '.join(notes)}"]
        if component.get("structural_history"):
            lines += ["", "Structural events across the commit range (including additions later removed):", ""]
            for event in component["structural_history"]:
                lines += [f"- {code(event['commit'][:12])} {code(event['status'])} {code(event['path'])}"]
        lines += [""]
    for error in report.get("errors", []):
        lines += ["**Update error:** " + code(error), ""]
    lines += ["The JSON artifact contains complete before/after tracked-file inventories and the full change list. "
              "The net comparison and intermediate structural events are both recorded; review the linked commit range for implementation details. "
              "Static checks and tests do not establish scientific correctness.", ""]
    return "\n".join(lines)


def save(report, directory):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    (directory / "report.json").write_text(json.dumps(report, indent=2, ensure_ascii=True) + "\n")
    (directory / "report.md").write_text(render(report))


def finalize(directory, validation):
    path = Path(directory) / "report.json"
    if path.exists():
        report = json.loads(path.read_text())
    else:
        report = {"components": {}, "errors": ["Upstream inspection did not produce a report"], "changed": False}
    report["validation"] = validation
    report["attention"] = bool(report.get("blocked") or report.get("errors") or validation != "success")
    save(report, directory)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--validation", required=True)
    args = parser.parse_args()
    finalize(args.directory, args.validation)
