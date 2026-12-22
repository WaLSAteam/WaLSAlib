# Developed by: WaLSA Team - Shahin Jafarzadeh et al.
# Part of WaLSAlib: https://github.com/WaLSAteam/WaLSAlib
# Licence: Apache License, Version 2.0.
# SPDX-License-Identifier: Apache-2.0
# https://www.apache.org/licenses/LICENSE-2.0

"""Offline upstream monitoring contracts using isolated synthetic Git repositories."""
import json
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))
import upstream_report as report
import sync_upstreams as sync


def git(repo, *args):
    return subprocess.check_output(["git", *args], cwd=repo, stderr=subprocess.PIPE).decode().strip()


def commit(repo, message):
    git(repo, "add", "-A")
    git(repo, "-c", "commit.gpgsign=false", "commit", "-qm", message)
    return git(repo, "rev-parse", "HEAD")


@pytest.fixture
def repository(tmp_path):
    repo = tmp_path / "upstream"
    repo.mkdir()
    git(repo, "init", "-q", "-b", "main")
    git(repo, "config", "user.name", "Test Maintainer")
    git(repo, "config", "user.email", "maintainer@example.invalid")
    (repo / "LICENSE").write_text("Example license\n")
    (repo / "core.py").write_text("def measure(value):\n    return value + 1\n")
    (repo / "old.txt").write_text("Stable content for rename detection\n" * 10)
    (repo / "removed.txt").write_text("Remove this file\n")
    old = commit(repo, "Initial sources")
    config = {"repository": str(repo), "ref": "main", "commit": old,
              "files": ["LICENSE", "core.py"]}
    return repo, config


def test_ordinary_algorithm_change_is_a_candidate(repository):
    repo, config = repository
    (repo / "core.py").write_text("def measure(value):\n    return value + 2\n")
    new = commit(repo, "Update algorithm")
    result = report.compare(repo, config, new)
    assert result["changed"] and result["commit_count"] == 1
    assert not result["review_reasons"]
    assert result["changes"][0]["bundled"]
    assert not result["changes"][0]["interface_changed"]


def test_complete_tree_includes_unbundled_add_delete_and_rename(repository):
    repo, config = repository
    (repo / "new helper.py").write_text("def helper():\n    pass\n")
    (repo / "removed.txt").unlink()
    (repo / "old.txt").rename(repo / "renamed.txt")
    result = report.compare(repo, config, commit(repo, "Reorganize files"))
    changes = {c["status"][0]: c for c in result["changes"]}
    assert set(changes) == {"A", "D", "R"}
    assert changes["A"]["path"] == "new helper.py"
    assert changes["R"]["old_path"] == "old.txt"
    assert changes["R"]["path"] == "renamed.txt"
    assert all(not c["bundled"] for c in result["changes"])
    assert "new helper.py" in result["after_inventory"]
    assert "removed.txt" in result["before_inventory"]
    assert result["review_reasons"]


@pytest.mark.parametrize("path, category", [
    ("requirements.txt", "dependencies"), ("nested/pyproject.toml", "dependencies"),
    ("LICENSE", "license"), ("nested/NOTICE", "license"),
    (".github/workflows/test.yml", "build/workflow"),
])
def test_dependency_license_and_build_paths_are_flagged(repository, path, category):
    repo, config = repository
    target = repo / path
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("updated\n")
    result = report.compare(repo, config, commit(repo, "Update declaration"))
    assert category in next(c for c in result["changes"] if c["path"] == path)["categories"]
    assert any("declarations changed" in reason for reason in result["review_reasons"])


@pytest.mark.parametrize("source, expected", [
    ("def measure(value, scale=1):\n    return value * scale\n", "interface_changed"),
    ("import new_helper\ndef measure(value):\n    return value\n", "imports_changed"),
    ("def invalid(:\n", "inspection_error"),
])
def test_interface_and_import_changes_require_review(repository, source, expected):
    repo, config = repository
    (repo / "core.py").write_text(source)
    result = report.compare(repo, config, commit(repo, "Change interface"))
    assert result["changes"][0][expected]
    assert result["review_reasons"]


def test_diverged_history_and_large_changes_require_review(repository):
    repo, config = repository
    (repo / "core.py").write_text("def measure(value):\n    return value + 2\n")
    config["commit"] = commit(repo, "Old branch")
    git(repo, "reset", "--hard", "HEAD~1")
    (repo / "core.py").write_text("def measure(value):\n    return value + 3\n")
    config["review_policy"] = {"large_change_lines": 1}
    result = report.compare(repo, config, commit(repo, "Replacement branch"))
    assert any("diverged" in r for r in result["review_reasons"])
    assert any("threshold" in r for r in result["review_reasons"])


def test_reports_survive_validation_failure_and_escape_file_names(tmp_path):
    data = {"components": {"<component>": {"error": "failed <inspection>"}},
            "errors": [], "blocked": True, "changed": True}
    report.save(data, tmp_path)
    result = report.finalize(tmp_path, "skipped")
    assert result["attention"]
    assert "&lt;inspection&gt;" in (tmp_path / "report.md").read_text()
    assert json.loads((tmp_path / "report.json").read_text())["validation"] == "skipped"
    missing = report.finalize(tmp_path / "missing", "failure")
    assert missing["attention"] and missing["errors"]


def setup_local_component(tmp_path, monkeypatch, config):
    root = tmp_path / "consumer"
    root.mkdir()
    lock = root / "vendor/upstream-lock.json"
    lock.parent.mkdir()
    lock.write_text(json.dumps({"components": {"Example": config}}))
    monkeypatch.setattr(sync, "ROOT", root)
    monkeypatch.setattr(sync, "LOCK", lock)
    before = lock.read_bytes()
    return root, lock, before


def test_blocked_update_reports_new_files_without_advancing_pins(repository, tmp_path, monkeypatch):
    repo, config = repository
    (repo / "helper.py").write_text("NEW_FILE = True\n")
    commit(repo, "Add helper")
    root, lock, before = setup_local_component(tmp_path, monkeypatch, config)
    out = tmp_path / "report"
    with pytest.raises(ValueError, match="pins were not advanced"):
        sync.run(update=True, report_dir=out)
    assert lock.read_bytes() == before
    result = json.loads((out / "report.json").read_text())
    assert result["blocked"]
    assert result["components"]["Example"]["changes"][0]["path"] == "helper.py"
    assert not (root / "src").exists()


def test_network_or_missing_history_errors_are_preserved(repository, tmp_path, monkeypatch):
    repo, config = repository
    config["commit"] = "0" * 40
    root, lock, before = setup_local_component(tmp_path, monkeypatch, config)
    out = tmp_path / "report"
    with pytest.raises(ValueError, match="pins were not advanced"):
        sync.run(update=True, report_dir=out)
    result = json.loads((out / "report.json").read_text())
    assert result["errors"] and result["components"]["Example"]["error"]
    assert lock.read_bytes() == before


def test_adapter_failure_also_preserves_report(repository, tmp_path, monkeypatch):
    repo, config = repository
    (repo / "core.py").write_text("def measure(value):\n    return value + 3\n")
    commit(repo, "Update algorithm")
    root, lock, before = setup_local_component(tmp_path, monkeypatch, config)
    out = tmp_path / "report"
    with pytest.raises(ValueError, match="configure a runtime adapter"):
        sync.run(update=True, report_dir=out)
    assert json.loads((out / "report.json").read_text())["blocked"]
    assert lock.read_bytes() == before


def test_component_specific_review_paths(repository):
    repo, config = repository
    config["review_policy"] = {"watch_paths": ["**/custom-settings.txt"]}
    (repo / "custom-settings.txt").write_text("one")
    config["commit"] = commit(repo, "Initial custom settings")
    (repo / "custom-settings.txt").write_text("two")
    result = report.compare(repo, config, commit(repo, "Change custom settings"))
    assert any("component-specific" in r for r in result["review_reasons"])


def test_real_adapter_update_and_explicit_review_acknowledgement(tmp_path, monkeypatch):
    repo = tmp_path / "source"
    repo.mkdir()
    git(repo, "init", "-q", "-b", "main")
    git(repo, "config", "user.name", "Test Maintainer")
    git(repo, "config", "user.email", "maintainer@example.invalid")
    config = json.loads((ROOT / "vendor/upstream-lock.json").read_text())["components"]["SoFT"]
    for path in config["files"]:
        target = repo / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes((ROOT / "vendor/SoFT" / path).read_bytes())
    config["commit"] = commit(repo, "Initial snapshot")
    config["repository"] = str(repo)
    root = tmp_path / "consumer"
    root.mkdir()
    lock = root / "vendor/upstream-lock.json"
    lock.parent.mkdir()
    lock.write_text(json.dumps({"components": {"SoFT": config}}))
    monkeypatch.setattr(sync, "ROOT", root)
    monkeypatch.setattr(sync, "LOCK", lock)
    with (repo / "soft/soft.py").open("a") as handle:
        handle.write("\n# Updated numerical method documentation.\n")
    candidate = commit(repo, "Update source documentation")
    sync.run(update=True, report_dir=tmp_path / "ordinary-report")
    sync.run(check=True)
    assert json.loads(lock.read_text())["components"]["SoFT"]["commit"] == candidate
    assert (root / "src/WaLSAlib/_vendor/soft/soft.py").exists()
    (repo / "new-helper.txt").write_text("Review whether this belongs in the bundle\n")
    candidate = commit(repo, "Add a separate upstream file")
    before = lock.read_bytes()
    with pytest.raises(ValueError, match="pins were not advanced"):
        sync.run(update=True, report_dir=tmp_path / "blocked-report")
    assert lock.read_bytes() == before
    sync.run(update=True, report_dir=tmp_path / "reviewed-report", accept_reviewed_changes=True)
    sync.run(check=True)
    assert json.loads(lock.read_text())["components"]["SoFT"]["commit"] == candidate
    assert not (root / "vendor/SoFT/new-helper.txt").exists()


def test_intermediate_file_addition_is_not_hidden_by_later_deletion(repository):
    repo, config = repository
    (repo / "temporary-module.py").write_text("def helper(): pass\n")
    addition = commit(repo, "Introduce a separate module")
    (repo / "temporary-module.py").unlink()
    head = commit(repo, "Remove the separate module")
    result = report.compare(repo, config, head)
    assert result["changes"] == []
    assert result["commit_count"] == 2
    assert [(e["status"], e["path"]) for e in result["structural_history"]] == [
        ("A", "temporary-module.py"), ("D", "temporary-module.py"),
    ]
    assert result["structural_history"][0]["commit"] == addition
    assert result["review_reasons"]


def test_constructor_and_decorator_changes_are_public_interface_changes():
    first = report.python_interface(b"class Model:\n    def __init__(self, value): pass\n")
    second = report.python_interface(b"class Model:\n    def __init__(self, value, scale): pass\n")
    assert first["public"] != second["public"]
    first = report.python_interface(b"def measure(value): pass\n")
    second = report.python_interface(b"@staticmethod\ndef measure(value): pass\n")
    assert first["public"] != second["public"]


def test_one_failed_component_does_not_hide_other_repository_changes(repository, tmp_path, monkeypatch):
    repo, config = repository
    bad = dict(config, commit="0" * 40)
    (repo / "additional.py").write_text("def feature(): pass\n")
    commit(repo, "Introduce an unbundled feature")
    root, lock, before = setup_local_component(tmp_path, monkeypatch, config)
    lock.write_text(json.dumps({"components": {"Unavailable": bad, "AnotherRepository": config}}))
    before = lock.read_bytes()
    out = tmp_path / "multi-report"
    with pytest.raises(ValueError, match="pins were not advanced"):
        sync.run(update=True, report_dir=out)
    result = json.loads((out / "report.json").read_text())
    assert result["components"]["Unavailable"]["error"]
    assert result["components"]["AnotherRepository"]["changes"][0]["path"] == "additional.py"
    assert lock.read_bytes() == before


def test_deleted_bundled_path_and_unusual_file_names_are_reported(repository):
    repo, config = repository
    (repo / "core.py").unlink()
    path = "helper\n<notice>.py"
    (repo / path).write_text("def helper(): pass\n")
    result = report.compare(repo, config, commit(repo, "Change layout"))
    assert result["missing_bundled_paths"] == ["core.py"]
    assert any(c["path"] == path for c in result["changes"])
    rendered = report.render({"components": {"Example": result}, "validation": "skipped"})
    assert "&lt;notice&gt;" in rendered
    assert "helper\\n" in rendered
