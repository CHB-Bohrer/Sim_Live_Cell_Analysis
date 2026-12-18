"""Where this project's files live outside the repo: ONE place, `local_paths.yaml` in the repo root.

    python tools/paths.py --check        print every location and whether it exists; exit 1 if a required one is missing
    python tools/paths.py --get KEY      print one location (for .cmd scripts)

`local_paths.yaml` is per-PC and gitignored; `local_paths.example.yaml` (in git) shows the keys and the target layout.
Values may use {home} (your user folder), {repo} (this repo) and {other_key}; `/` or `\\` both work.
If data_dir / results_dir / documents_dir are left out they default to data/, results_raw/ and documents/ under
project_dropbox, so moving the project's Dropbox folder means changing the project_dropbox line.

Override: if the environment variable SIMLIVE_DATA is set, data_dir, results_dir and documents_dir all point at it
(the old one-folder layout; handy for tests and other PCs). Without local_paths.yaml (fresh clone, CI) the three fall
back to <repo>/data.

Standard library only (no PyYAML), so it also runs from the tutorial venvs. The file is flat `key: value` YAML.
"""
from __future__ import annotations

import os
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
LOCAL_FILE = REPO / "local_paths.yaml"
ENV_OVERRIDE = "SIMLIVE_DATA"

# key -> (required for --check, what it is)
KEYS = {
    "dropbox_root": (True, "your Dropbox folder"),
    "project_dropbox": (True, "this project's folder in Dropbox"),
    "data_dir": (True, "inputs and large datasets (chromatin/ polymer library)"),
    "results_dir": (True, "run outputs, scans, caches (runs/, sweeps/, mcmc_check/, probe_sweeps/, logs/)"),
    "documents_dir": (True, "documents and tutorial media (tutorial/ screenshots and videos)"),
    "lab_notebook_dir": (True, "lab notebook entries for this project"),
    "tutorial_venv": (False, "venv with playwright + imageio-ffmpeg for the tutorial screenshots (local, rebuildable)"),
    "kokoro_dir": (False, "Kokoro text-to-speech venv (v/) and model files (model/) (local, rebuildable)"),
}
DEFAULTS = {
    "data_dir": "{project_dropbox}/data",
    "results_dir": "{project_dropbox}/results_raw",
    "documents_dir": "{project_dropbox}/documents",
}


def _parse(text: str) -> dict[str, str]:
    out = {}
    for n, line in enumerate(text.splitlines(), 1):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*:\s*(.*)$", s)
        if not m:
            raise ValueError(f"local_paths.yaml line {n}: expected 'key: value', got {line!r}")
        key, val = m.group(1), m.group(2).strip()
        if val[:1] in "\"'":                                   # quoted: take what is inside the quotes
            q = val[0]
            end = val.find(q, 1)
            if end < 0:
                raise ValueError(f"local_paths.yaml line {n}: unclosed quote")
            val = val[1:end]
        else:
            val = re.split(r"\s+#", val, 1)[0].strip()           # unquoted: strip a trailing comment
        out[key] = val
    return out


def _expand(raw: dict[str, str]) -> dict[str, Path]:
    vals = {**DEFAULTS, **raw}
    done: dict[str, str] = {"home": str(Path.home()), "repo": str(REPO)}

    def resolve(key: str, stack: tuple = ()) -> str:
        if key in done:
            return done[key]
        if key in stack:
            raise ValueError(f"local_paths.yaml: {key} refers to itself ({' -> '.join(stack + (key,))})")
        if key not in vals:
            raise KeyError(f"local_paths.yaml: {{{key}}} is used but not set")
        done[key] = re.sub(r"\{(\w+)\}", lambda m: resolve(m.group(1), stack + (key,)), vals[key])
        return done[key]

    return {k: Path(os.path.normpath(os.path.expandvars(resolve(k)))) for k in vals}


def load(path: Path | None = None) -> dict[str, Path]:
    """All configured locations as Paths (SIMLIVE_DATA override applied)."""
    f = path or LOCAL_FILE
    out = _expand(_parse(f.read_text(encoding="utf-8"))) if f.exists() else {}
    if not f.exists():
        for k in DEFAULTS:
            out[k] = REPO / "data"
    env = os.environ.get(ENV_OVERRIDE)
    if env:
        for k in DEFAULTS:
            out[k] = Path(env)
    return out


def get(key: str) -> Path | None:
    return load().get(key)


def check() -> int:
    env = os.environ.get(ENV_OVERRIDE)
    if not LOCAL_FILE.exists():
        print(f"MISSING {LOCAL_FILE.name}: copy local_paths.example.yaml to local_paths.yaml and set the paths for this PC.")
    else:
        print(f"Paths from {LOCAL_FILE}")
    if env:
        print(f"NOTE: {ENV_OVERRIDE}={env} is set, so data_dir, results_dir and documents_dir all use it.")
    paths = load()
    bad = 0 if LOCAL_FILE.exists() else 1
    for key, (required, what) in KEYS.items():
        p = paths.get(key)
        if p is None:
            state = "NOT SET" + ("  <-- required" if required else " (optional)")
            bad += required
        elif p.is_dir():
            state = "ok"
        else:
            state = "MISSING" + ("  <-- required" if required else " (optional)")
            bad += required
        print(f"  {key:<17} {state:<22} {p if p else ''}")
        print(f"  {'':<17} {what}")
    for key in sorted(set(paths) - set(KEYS)):
        print(f"  {key:<17} {'ok' if paths[key].exists() else 'MISSING (extra key)':<22} {paths[key]}")
    print("All required locations exist." if not bad else f"{bad} required location(s) missing.")
    return 1 if bad else 0


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["--get"] and len(a) == 2:
        p = get(a[1])
        if p is None:
            sys.exit(f"{a[1]} is not set in {LOCAL_FILE.name}")
        print(p)
    elif a in ([], ["--check"]):
        sys.exit(check())
    else:
        sys.exit(__doc__)
