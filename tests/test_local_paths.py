"""tools/paths.py: local_paths.yaml parsing, {key} templates, defaults under project_dropbox, the SIMLIVE_DATA override."""
import importlib.util
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("paths_under_test", REPO / "tools" / "paths.py")
paths = importlib.util.module_from_spec(spec)
spec.loader.exec_module(paths)


def test_templates_and_defaults(tmp_path, monkeypatch):
    monkeypatch.delenv("SIMLIVE_DATA", raising=False)
    f = tmp_path / "local_paths.yaml"
    f.write_text('# comment\ndropbox_root: "D:/Box"\nproject_dropbox: {dropbox_root}/Projects/X   # trailing comment\n'
                 "lab_notebook_dir: '{dropbox_root}/1 OSU Lab/nb'\n", encoding="utf-8")
    p = paths.load(f)
    assert p["project_dropbox"] == Path("D:/Box/Projects/X")
    assert p["data_dir"] == Path("D:/Box/Projects/X/data")
    assert p["results_dir"] == Path("D:/Box/Projects/X/results_raw")
    assert p["documents_dir"] == Path("D:/Box/Projects/X/documents")
    assert p["lab_notebook_dir"] == Path("D:/Box/1 OSU Lab/nb")


def test_explicit_value_beats_default_and_env_beats_both(tmp_path, monkeypatch):
    f = tmp_path / "local_paths.yaml"
    f.write_text("dropbox_root: D:/Box\nproject_dropbox: D:/Box/P\ndata_dir: '{project_dropbox}/simulation_data'\n", encoding="utf-8")
    monkeypatch.delenv("SIMLIVE_DATA", raising=False)
    assert paths.load(f)["data_dir"] == Path("D:/Box/P/simulation_data")
    monkeypatch.setenv("SIMLIVE_DATA", str(tmp_path))
    p = paths.load(f)
    assert p["data_dir"] == p["results_dir"] == p["documents_dir"] == tmp_path


def test_no_file_falls_back_to_repo_data(tmp_path, monkeypatch):
    monkeypatch.delenv("SIMLIVE_DATA", raising=False)
    p = paths.load(tmp_path / "missing.yaml")
    assert p["data_dir"] == p["results_dir"] == REPO / "data"
