"""Dashboard: set parameters, run the cell-tracking simulation, and see what happened.

    scripts\\dashboard.cmd          (opens http://localhost:8501)
"""
import colorsys
import json
import os
import subprocess
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import streamlit as st
import tifffile
import yaml
from scipy import ndimage as ndi
from skimage.segmentation import find_boundaries

from simlive.io.runs import RESULTS_DIR, REPO_ROOT, load_config

# NOTE: the simulation (PyTorch/OpenMM/GPU) runs in a separate process (scripts/run_tracking_demo.py). Importing
# torch into this web server clashes with the plotting libraries' OpenMP runtime on Windows and crashes it.

RUNS = RESULTS_DIR / "runs"
DEFAULT_CFG = REPO_ROOT / "configs" / "tracking_demo.yaml"
VARIANT_LABEL = {"auto_masks": "Automatic segmentation (realistic)", "gt_masks": "Ground-truth masks (linking error only)"}

st.set_page_config(page_title="Sim Live Cell Analysis", page_icon="🧬", layout="wide")
import style  # noqa: E402  (app/style.py: page CSS + matplotlib defaults)
import sweep_plot  # noqa: E402  (app/sweep_plot.py: readable sweep plots)

style.apply(st)


# ----------------------------------------------------------------------------- helpers
def color_for(i: int) -> np.ndarray:
    """Stable color per ID (golden-ratio hue spacing), so one ID is always the same color."""
    return np.array(colorsys.hsv_to_rgb((i * 0.61803398875) % 1.0, 0.65, 1.0))


def lut(max_id: int, mapping: dict[int, np.ndarray]) -> np.ndarray:
    t = np.zeros((max_id + 1, 3))
    for k, v in mapping.items():
        t[k] = v
    return t


def list_runs() -> list[Path]:
    rs = [p for p in RUNS.glob("*") if (p / "stage7_validation" / "id_matches_auto_masks.csv").exists()]
    return sorted(rs, key=lambda p: (p / "stage7_validation" / "metrics.json").stat().st_mtime, reverse=True)


@st.cache_resource(show_spinner=False)
def load_run(path: str, stamp: float):
    r = Path(path)
    s3, s4, s7 = r / "stage3_microscopy", r / "stage4_segtrack", r / "stage7_validation"
    out = {
        "img": tifffile.imread(s3 / "nucleus.tif"), "gt": tifffile.imread(s3 / "labels.tif"),
        # cells_image.csv = cells.csv moved by the stage drift (where the nuclei really are in the images); older runs have only cells.csv
        "cells": pd.read_csv(s3 / "cells_image.csv" if (s3 / "cells_image.csv").exists() else r / "stage2_cells" / "cells.csv"),
        "cfg": yaml.safe_load((r / "stage2_cells" / "params.yaml").read_text()),
        "metrics": json.loads((s7 / "metrics.json").read_text()), "v": {},
    }
    for v in ("gt_masks", "auto_masks"):
        matches = pd.read_csv(s7 / f"id_matches_{v}.csv")
        dom = (matches[matches.pred_id > 0].groupby("pred_id").gt_id.agg(lambda s: s.mode().iloc[0])).to_dict()
        out["v"][v] = {
            "trk": tifffile.imread(s4 / f"tracked_{v}.tif"), "matches": matches, "dominant": dom,
            "events": pd.read_csv(s7 / f"id_switch_events_{v}.csv"), "per_cell": pd.read_csv(s7 / f"id_per_cell_{v}.csv"),
            "parent_of": pd.read_csv(s4 / f"tracks_{v}.csv").set_index("label").parent.to_dict(),
        }
    out["v"]["auto_masks"]["seg"] = tifffile.imread(s4 / "auto_segmentation.tif")
    return out


@st.cache_resource(show_spinner=False, max_entries=4)
def movie_state(path: str, stamp: float, variant: str) -> dict:
    """Per-run lookups for drawing movie frames (incl. the grey scale over the whole movie), computed once per run and variant."""
    from fastview import prepare_movie_state

    return prepare_movie_state(load_run(path, stamp), variant)


@st.cache_resource(show_spinner=False, max_entries=8)
def tracked_paths(path: str, stamp: float, variant: str) -> dict:
    """Centroid path (x, y in um) of every tracked label, computed once per run and variant (was recomputed on every visit: ~1.6 s)."""
    R_ = load_run(path, stamp)
    px = R_["cfg"]["optics"]["pixel_size_nm"] / 1000.0
    trk, paths = R_["v"][variant]["trk"], {}
    for t in range(len(trk)):
        ids = [i for i in np.unique(trk[t]) if i > 0]
        for i, (cy, cx) in zip(ids, ndi.center_of_mass(trk[t] > 0, trk[t], ids)):
            paths.setdefault(i, []).append((cx * px, cy * px))
    return {p: np.array(v) for p, v in paths.items()}


def draw_labels(ax, lab, rgb_lut, texts=True, alpha=0.5):
    h, w = lab.shape
    rgba = np.zeros((h, w, 4))
    rgba[..., :3] = rgb_lut[lab]
    rgba[..., 3] = np.where(lab > 0, alpha, 0)
    ax.imshow(rgba, interpolation="nearest")
    if texts:
        ids = [i for i in np.unique(lab) if i > 0]
        if ids:
            for i, (cy, cx) in zip(ids, ndi.center_of_mass(lab > 0, lab, ids)):
                ax.text(cx, cy, str(i), color="white", fontsize=8, ha="center", va="center", weight="bold")


def outline(ax, mask, color):
    if mask.any():
        b = find_boundaries(mask, mode="inner")
        o = np.zeros(mask.shape + (4,)); o[b] = (*color, 1.0)
        ax.imshow(o, interpolation="nearest")


def error_frames(R, variant) -> list[int]:
    """Frames where something went wrong: an identity switch or a true cell the tracker's masks missed."""
    V = R["v"][variant]
    m = V["matches"]
    return sorted(set(V["events"].t) | set(m[m.pred_id == 0].t))


def crowding_table(cells: pd.DataFrame) -> pd.DataFrame:
    """Per cell and frame: edge-to-edge gap to the nearest other nucleus (centre distance minus both mean radii, µm) and the step since the
    previous frame (µm)."""
    rows = []
    for t, g in cells.groupby("t"):
        xy, r = g[["x_um", "y_um"]].to_numpy(), g.radius_um.to_numpy()
        if len(g) > 1:
            d = np.hypot(xy[:, None, 0] - xy[None, :, 0], xy[:, None, 1] - xy[None, :, 1]) - r[:, None] - r[None, :]
            np.fill_diagonal(d, np.inf)
            gap = d.min(axis=1)
        else:
            gap = np.full(len(g), np.inf)
        rows.append(pd.DataFrame({"t": t, "cell_id": g.cell_id.to_numpy(), "gap_um": gap}))
    out = pd.concat(rows, ignore_index=True)
    c = cells.sort_values(["cell_id", "t"])
    step = np.hypot(c.groupby("cell_id").x_um.diff(), c.groupby("cell_id").y_um.diff())
    return out.merge(c.assign(step_um=step)[["t", "cell_id", "step_um"]], on=["t", "cell_id"])


def trajectory_figure(R, variant):
    cfg = R["cfg"]
    V = R["v"][variant]
    fig, axes = plt.subplots(1, 3, figsize=(17, 6.2), gridspec_kw={"width_ratios": [1.25, 1, 1]})
    ax = axes[0]
    c = R["cells"]
    for cid, g in c.groupby("cell_id"):
        ax.plot(g.x_um, g.y_um, "-", color=color_for(cid), lw=1.4, alpha=0.85)
    paths = tracked_paths(str(run_path), (run_path / "stage7_validation" / "metrics.json").stat().st_mtime, variant)
    for p, pts in paths.items():
        ax.plot(pts[:, 0], pts[:, 1], "--", color="#e5e7eb", lw=0.7, alpha=0.7)
    ev = V["events"]
    for r in ev.itertuples():
        row = c[(c.cell_id == r.gt_id) & (c.t == r.t)]
        if len(row):
            ax.plot(row.x_um.iloc[0], row.y_um.iloc[0], "x", color="#f87171", ms=11, mew=2.5)
    ax.set_xlim(0, cfg["geometry"]["fov_um"][1]); ax.set_ylim(cfg["geometry"]["fov_um"][0], 0)
    ax.set_aspect("equal"); ax.set_xlabel("x (µm)"); ax.set_ylabel("y (µm)")
    ax.set_title(f"True paths (colour per cell), tracked paths (white dashed); × = identity switch ({len(ev)})")
    # why: crowding and speed at the switches vs everywhere
    cr = crowding_table(c)
    sw = cr.merge(ev[["t", "gt_id"]].rename(columns={"gt_id": "cell_id"}), on=["t", "cell_id"])
    for a, col, lab, lim in ((axes[1], "gap_um", "gap to the nearest nucleus (µm)", None),
                             (axes[2], "step_um", "moved since the previous frame (µm)", None)):
        v_all = cr[col].replace([np.inf, -np.inf], np.nan).dropna()
        v_sw = sw[col].replace([np.inf, -np.inf], np.nan).dropna()
        if not len(v_all):
            continue
        bins = np.linspace(np.nanpercentile(v_all, 0.5), np.nanpercentile(v_all, 99.5), 30)
        a.hist(v_all.clip(bins[0], bins[-1]), bins=bins, density=True, color="#60a5fa", alpha=0.55, label=f"all cell-frames ({len(v_all)})")
        if len(v_sw):
            a.hist(v_sw.clip(bins[0], bins[-1]), bins=bins, density=True, color="#f87171", alpha=0.75, histtype="stepfilled",
                   label=f"frames with an identity switch ({len(v_sw)})")
            a.axvline(float(v_sw.median()), color="#f87171", lw=1.5, ls="--")
        a.axvline(float(v_all.median()), color="#60a5fa", lw=1.5, ls="--")
        a.set_xlabel(lab)
        a.set_ylabel("share (density)")
        a.legend(fontsize=9, loc="upper right")
    axes[1].set_title("Are switches where nuclei crowd? (dashed = medians)")
    axes[2].set_title("…or where they move fast?")
    fig.tight_layout()
    return fig


# ----------------------------------------------------------------------------- sidebar
st.sidebar.markdown("## 🧬 Sim Live Cell Analysis")
st.sidebar.caption("Simulated live-cell movies with known ground truth, to test tracking and locus analysis.")
base = load_config(DEFAULT_CFG)

def error_controls(prefix: str, default_on: bool = True) -> list[str]:
    """Image-error switches for a form: master checkbox + a list of sources to switch off. Returns `--set` overrides."""
    from simlive.stage3_microscopy import errors as ERR

    st.markdown("**Image errors**")
    st.caption("Real microscope images differ from the truth in ~22 ways (drift, blur, noise, camera defects…). The 🖼 Images tab shows each one.")
    on = st.checkbox("Include realistic image errors", default_on, key=f"{prefix}_ie_on",
                     help="Off = the simple original model (blur, bleaching, constant background, shot and read noise only). "
                          "On = all sources below, each with its own placeholder settings from the config file.")
    off = st.multiselect("…but switch these off", ERR.ORDER, key=f"{prefix}_ie_off", format_func=lambda s: ERR.SOURCES[s]["title"],
                         help="Useful to see what one error does: switch it off and compare the two runs.")
    return ["imaging_errors.enabled=" + ("true" if on else "false")] + ([f"imaging_errors.{s}.enabled=false" for s in off] if on else [])


with st.sidebar.expander("➕ New simulation", expanded=not list_runs()):
    with st.form("sim"):
        st.caption("Defaults come from configs/tracking_demo.yaml")
        seed = st.number_input("Random seed", 0, 10_000, int(base["seed"]))
        st.markdown("**Acquisition**"); st.caption("How the movie is recorded: number of images and the time between them.")
        n_frames = st.slider("Frames", 10, 120, int(base["acquisition"]["n_frames"]), help="How many images the movie has. More frames = longer movie and a harder tracking problem.")
        dt = st.number_input("Frame interval (s)", 5, 3600, int(base["acquisition"]["frame_interval_s"]), help="Seconds between images. Longer intervals let cells move farther between frames, which makes linking harder.")
        st.markdown("**Cells and motion**"); st.caption("How many nuclei there are and how they move, collide and divide (stage 2).")
        n_cells = st.slider("Initial cells", 3, 80, int(base["cells"]["n_cells"]), help="Cells at the start. More cells in the same field means more crowding and touching nuclei.")
        fov = st.slider("Field of view (µm, square)", 60, 400, int(base["geometry"]["fov_um"][0]), help="Side length of the square imaged area.")
        radius = st.slider("Nuclear radius (µm)", 3.0, 12.0, float(base["geometry"]["cell_radius_um"]), 0.5)
        speed = st.slider("Speed scale (1 = default, 0.5 = half as fast)", 0.0, 2.0, float(base["motion"]["speed_scale"]), 0.05, help="Multiplies the cell speed. The most important setting for tracking errors.")
        D = st.number_input("Diffusion D (µm²/s)", 0.0, 1.0, float(base["motion"]["D_um2_s"]), 0.005, format="%.4f", help="Random-walk part of the cell motion.")
        drift = st.number_input("Directed speed (µm/s)", 0.0, 0.1, float(base["motion"]["drift_um_s"]), 0.002, format="%.4f", help="Persistent, directed part of the cell motion.")
        p_div = st.slider("Division probability per cell per frame", 0.0, 0.1, float(base["cells"]["p_divide_per_frame"]), 0.005)
        st.markdown("**Nuclear shape**"); st.caption("How round, lumpy and changeable each nucleus is.")
        aspect = st.slider("Mean aspect ratio (1 = round)", 1.0, 2.5, float(base["geometry"]["shape"]["aspect_mean"]), 0.05, help="Average nucleus elongation: 1 is a circle, 2 is twice as long as wide.")
        deform = st.slider("Deformation (bumps/dents)", 0.0, 0.25, float(base["geometry"]["shape"]["deform_amp"]), 0.01)
        persist = st.slider("Shape persistence", 0.0, 0.99, float(base["geometry"]["shape"]["persistence"]), 0.01, help="How slowly the shape changes from frame to frame (high = stable shapes).")
        st.markdown("**Nuclear texture** (chromatin-like structure, fixed to each nucleus)")
        tex_c = st.slider("Texture contrast (0 = uniform blob)", 0.0, 0.8, float(base["nucleus_texture"]["contrast"]), 0.05)
        n_nuc = st.slider("Dark nucleoli per nucleus (average)", 0.0, 5.0, float(base["nucleus_texture"]["n_nucleoli"]), 0.5)
        st.markdown("**Imaging**"); st.caption("Basic microscope and camera settings. Many more sources of image error are under Image errors below.")
        photons = st.number_input("Photons/pixel/s (brightness)", 10, 100000, int(base["optics"]["photons_per_px_s"]), 100, help="Nuclear brightness. Lower values mean a noisier image.")
        read_noise = st.number_input("Camera read noise (e-)", 0.0, 20.0, float(base["optics"]["read_noise_e"]), 0.5, help="Electrons of camera noise added to every pixel.")
        pix = st.number_input("Pixel size (nm)", 50, 2000, int(base["optics"]["pixel_size_nm"]), 10, help="Size of one pixel in the sample plane.")
        NA = st.number_input("NA", 0.3, 1.7, float(base["optics"]["NA"]), 0.05, help="Numerical aperture of the objective: sets the blur (PSF) size.")
        st.markdown("**Segmentation and tracker**"); st.caption("The software being tested: first find every nucleus in each image (segmentation), then follow them through time (tracking).")
        seg_method = st.selectbox("Segmentation", ["cellpose", "threshold_watershed"],
                                  0 if base["segmentation"]["method"] == "cellpose" else 1)
        mode = st.selectbox("Trackastra mode", ["greedy", "greedy_nodiv", "ilp"], 0)
        ie_ov = error_controls("sim")
        go = st.form_submit_button("▶ Run simulation", type="primary", width="stretch")

with st.sidebar.expander("🔬 New single-cell loci run"):
    st.caption("Uses configs/loci_demo.yaml: fine pixels, a few cells, two coloured loci per nucleus (stand-in "
               "dynamics), then isolates every cell and locates the loci in each one in parallel (about 2 minutes).")
    with st.form("loci_sim"):
        l_seed = st.number_input("Random seed", 0, 10_000, 1, key="l_seed", help="Same settings + same seed = the same movie every time.")
        l_cells = st.slider("Cells in the field", 2, 20, 8, key="l_cells", help="Each cell gets its own two loci (and, with the library source, its own saved polymer simulation).")
        l_frames = st.slider("Frames", 20, 300, 120, key="l_frames", help="Number of images. With transcription, make the movie long compared with the burst time (tens of minutes).")
        l_dt = st.number_input("Frame interval (s)", 1, 600, 10, key="l_dt", help="Seconds between images. Overrides the interval in the Transcription tab for this run.")
        l_speed = st.slider("Cell speed scale", 0.0, 2.0, 0.4, 0.05, key="l_speed", help="Multiplies how fast the cells move (0.4 keeps tracking easy).")
        l_phot = st.number_input("Photons per locus per second", 200, 100000, 6000, 200, key="l_phot", help="Brightness of each locus spot. A placeholder until measured.")
        l_div = st.slider("Division probability per cell per frame", 0.0, 0.05, 0.0, 0.005, key="l_div", help="Chance per frame that a cell divides into two.")
        l_inst = st.radio("Microscope", ["generic", "vutara_vxl", "vutara_vxl_biplane"], key="l_inst", horizontal=True,
                          format_func={"generic": "Generic placeholder", "vutara_vxl": "Bruker Vutara VXL (widefield mode)",
                                        "vutara_vxl_biplane": "Bruker Vutara VXL (biplane 3D mode)"}.get,
                          help="Vutara VXL: 60x / 1.3 NA silicone objective, ~100 nm pixels, Orca Fusion BT (QE 95%), flat top-hat light, colours "
                               "taken one after another (bleed-through from the spectra: ~0.04%; the loci move between colour exposures). "
                               "Biplane 3D mode: two planes 600 nm apart at once (half the light each), stepped through the nucleus, with fiducial beads; it sets its own z-stack, so the 3D options below are ignored. "
                               "Sources and assumptions: docs/INSTRUMENTS.md.")
        l_fov = st.slider("Field of view (µm, square)", 30, 120, 80, 5, key="l_fov",
                          help="Side length of the imaged area. A smaller field is much cheaper for z-stacks (50 µm is a good start).")
        l_out = st.slider("Room outside the field (µm)", 0, 40, 0, 5, key="l_out",
                          help="0 = cells bounce off the edge of the image. More = cells live in a larger area, wander out of view and new ones "
                               "walk in (unbleached, if the light only falls on the imaged field). Add cells to keep the density.")
        l_pcb = st.checkbox("Bleach each cell by the light it has received", True, key="l_pcb",
                            help="Each cell bleaches by its own light dose: the uneven illumination along its path, nothing while outside the lit "
                                 "area, daughters inherit the mother's dose. Off = one bleaching curve for the whole movie (the original model).")
        st.markdown("**3D z-stacks**")
        st.caption("Instead of one picture per frame, record a stack of planes at different heights. Nuclei become 3D ellipsoids, loci get a "
                   "height, and the microscope blurs along z as well. Segmentation and tracking use the maximum projection; the loci are located in 3D.")
        l_3d = st.checkbox("Record 3D z-stacks", False, key="l_3d",
                           help="Needs lots of disk space: frames × planes × pixels² × 3 colours × 2 bytes (the page warns before a very large run).")
        l_nz = st.slider("Planes per stack", 5, 31, 15, 2, key="l_nz", help="Number of planes in each stack (used only for z-stacks).")
        l_dz = st.number_input("Plane spacing (µm)", 0.2, 2.0, 0.8, 0.1, key="l_dz",
                               help="Distance between planes. The axial blur is about 0.4 µm (sigma) for widefield: spacing much larger than that undersamples z.")
        l_fid = st.checkbox("Fiducial beads on the slide (z-stacks)", True, key="l_fid",
                            help="A few bright beads lie on the slide in every image and in every colour. They show how far each frame has drifted in x, y and z. "
                                 "The stack is lowered so that it reaches the slide. See the 📍 Stage & fiducials tab.")
        l_nfid = st.slider("Number of beads", 2, 16, 8, key="l_nfid", help="Beads are placed away from every nucleus.")
        l_conf = st.checkbox("Confocal instead of widefield", False, key="l_conf",
                             help="A confocal / spinning-disk microscope has a narrower axial PSF and a narrower lateral PSF than widefield.")
        st.markdown("**Calibration**")
        l_cal = st.checkbox("Simulate and apply a calibration", True, key="l_cal",
                            help="Acquire dark frames, a flat-field slide and a bead slide of the same instrument, estimate the instrument from them, "
                                 "and analyse the loci a second time with the calibration applied. See the 🎯 Calibration tab.")
        l_src = st.radio("Where do the locus movements come from?", ["toy", "library"], key="l_src",
                         format_func={"toy": "Invented stand-in motion (fast, no library needed)",
                                      "library": "Saved chromatin library, with my choice from the 🗂 Library tab"}.get,
                         help="The library option uses polymer simulations made on the GPU. Pick which ones in the Library tab.")
        l_probes = st.checkbox("Model probe binding at the two loci (settings from the 🧪 Probes tab)", False, key="l_probes",
                               help="Locus brightness then follows a stochastic model of probes binding, scanning and falling off.")
        l_tx = st.checkbox("Model distance-dependent transcription: MS2 spots (settings from the ⚡ Transcription tab)", False, key="l_tx",
                           help="Adds bright MS2 spots at the promoter in the nuclear channel; the promoter turns ON more often when the "
                                "enhancer is close. Works best with the saved chromatin library (real distances).")
        st.markdown("**Promoter-enhancer copies and stray spots**")
        st.caption("A cell can hold more than one promoter-enhancer pair (e.g. both alleles labelled), each with its own chromatin motion and its "
                   "own bursting. Stray spots are short-lived decoys (probe or MCP aggregates) the spot finder must ignore.")
        l_two = st.slider("Share of cells with two copies", 0.0, 1.0, 0.5, 0.1, key="l_two",
                          help="0 = one promoter-enhancer pair in every cell (the original model); 1 = two pairs in every cell.")
        l_kon2 = st.number_input("Copy 1 bursts this many times as often (× k_on)", 0.25, 10.0, 2.0, 0.25, key="l_kon2",
                                 help="Separate bursting dynamics: the second copy's promoter switches ON this many times as often as the first. "
                                      "1 = the same gene, independent bursts. Different values make a mix-up of the copies visible in the results.")
        l_ms2all = st.checkbox("MS2 cassette on every copy", True, key="l_ms2all", help="Off = only copy 0 carries MS2 (the other copy still transcribes, unseen).")
        l_stray = st.slider("Stray spots: new ones per nucleus per minute (each colour)", 0.0, 6.0, 1.0, 0.5, key="l_stray",
                            help="Each lives about a minute and wanders inside the nucleus, so this is also roughly how many are present at once. 0 = none.")
        l_stray_b = st.slider("Stray spot brightness (× a locus spot)", 0.1, 3.0, 0.7, 0.1, key="l_stray_b")
        st.markdown("**Spot finding (stage 6)**")
        st.caption("How each locus is found in each cell. The 🔎 Spot finding tab shows every step and compares methods.")
        l_meth = st.radio("Method", ["dog_viterbi", "brightest"], key="l_meth", horizontal=True,
                          format_func={"dog_viterbi": "Chen 2025 (DoG + Viterbi)", "brightest": "Original: brightest pixel"}.get,
                          help="dog_viterbi: median filter, difference of Gaussians with a low threshold, then the most likely path through "
                               "the candidates over the whole movie (Chen et al. 2025, NSMB). brightest: the original placeholder.")
        l_snr = st.slider("Candidate threshold (× noise, dog_viterbi)", 2.0, 8.0, 3.0, 0.5, key="l_snr",
                          help="Low on purpose: more candidates, and the Viterbi path picks the real spot among them.")
        l_maxc = st.slider("Copies per cell the spot finder looks for", 1, 4, 2, key="l_maxc",
                           help="1 = one path per colour (Chen et al.). More = the multi-copy linker: several paths per colour, a path counts as a locus "
                                "only if it is there in most frames (strays live ~1 min), and promoter paths are paired with enhancer paths.")
        l_prior = st.radio("Pair prior: use the other colour of the same copy to choose spots", ["gauss", "gate", "none"], key="l_prior", horizontal=True,
                           format_func={"gauss": "Smooth (default)", "gate": "Flat 1.5 µm gate", "none": "None"}.get,
                           help="Each copy's paths are found again with candidates far from the partner colour penalised. Smooth: fewest wrong picks "
                                "and keeps close copies apart, but skips ~2% of frames, mostly ones with a large distance. Flat gate: no preference "
                                "inside 1.5 µm, so copies closer than ~1 µm can swap. Measured over 25 movies: docs/SPOT_FINDING.md.")
        l_ie = error_controls("loci")
        go_loci = st.form_submit_button("▶ Run single-cell loci simulation", type="primary", width="stretch")


def launch(overrides, config=None):
    """Run scripts/run_tracking_demo.py in a separate process and stream its progress into the page."""
    from simlive.stage2_cells.motion import placement_problem

    # the nuclei of the first frame must fit in the field (e.g. 8 nuclei do not fit in the 40 um biplane field): say so before starting
    problem = placement_problem(load_config(config or REPO_ROOT / "configs" / "tracking_demo.yaml", list(overrides)))
    if problem:
        st.error(f"Not started: {problem}.")
        return
    cmd = [sys.executable, str(REPO_ROOT / "scripts" / "run_tracking_demo.py")]
    if config:
        cmd += ["--config", str(config)]
    for o in overrides:
        cmd += ["--set", o]
    with st.status("Running simulation…", expanded=True) as status:
        proc = subprocess.Popen(cmd, cwd=REPO_ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                encoding="utf-8", errors="replace",   # default cp1252 crashed the page on any non-ASCII output
                                env={**os.environ, "PYTHONUNBUFFERED": "1", "PYTHONIOENCODING": "utf-8"})
        log, run_name = [], None
        for line in proc.stdout:
            line = line.rstrip()
            log.append(line)
            if line.startswith("Run folder:"):
                run_name = Path(line.split(":", 1)[1].strip()).name
            if line.startswith(("Stage", "Run folder", "Done")):
                st.write(line)
        if proc.wait() == 0 and run_name:
            status.update(label="Done", state="complete", expanded=False)
            st.session_state["run"] = run_name
            st.session_state["frame"] = 0
        else:
            status.update(label="Failed", state="error")
            st.error("The simulation process failed. Last output:")
            st.code("\n".join(log[-40:]))


if go:
    launch([
        f"seed={seed}", f"acquisition.n_frames={n_frames}", f"acquisition.frame_interval_s={dt}",
        f"cells.n_cells={n_cells}", f"cells.p_divide_per_frame={p_div}", f"geometry.fov_um=[{fov}, {fov}]",
        f"geometry.cell_radius_um={radius}", f"motion.D_um2_s={D}", f"motion.drift_um_s={drift}",
        f"geometry.shape.aspect_mean={aspect}", f"geometry.shape.deform_amp={deform}",
        f"geometry.shape.persistence={persist}", f"optics.photons_per_px_s={photons}",
        f"optics.read_noise_e={read_noise}", f"optics.pixel_size_nm={pix}", f"optics.NA={NA}",
        f"tracking.mode={mode}", f"nucleus_texture.contrast={tex_c}", f"nucleus_texture.n_nucleoli={n_nuc}",
        f"segmentation.method={seg_method}", f"motion.speed_scale={speed}", *ie_ov])
if go_loci:
    common = [f"seed={l_seed}", f"cells.n_cells={l_cells}", f"acquisition.n_frames={l_frames}",
              f"acquisition.frame_interval_s={l_dt}", f"motion.speed_scale={l_speed}",
              f"loci.photons_per_locus_s={l_phot}", f"cells.p_divide_per_frame={l_div}", f"geometry.fov_um=[{l_fov}, {l_fov}]", *l_ie,
              f"calibration.simulate={'true' if l_cal else 'false'}", f"calibration.apply={'true' if l_cal else 'false'}",
              f"locus_analysis.method={l_meth}", f"locus_analysis.dog_snr={l_snr}",
              f"locus_analysis.max_copies={l_maxc}", f"locus_analysis.pair_prior={l_prior}", "locus_analysis.pair_gate_um=1.5",
              f"loci.copies.n=[1, 2]", f"loci.copies.weights=[{1 - l_two:g}, {l_two:g}]", f"loci.copies.ms2={'all' if l_ms2all else 'first'}",
              f"imaging_errors.stray_spots.enabled={'true' if l_stray > 0 else 'false'}", f"imaging_errors.stray_spots.rate_per_min={l_stray}",
              f"imaging_errors.stray_spots.brightness={l_stray_b}",
              f"geometry.outside_um={l_out}", f"imaging_errors.bleaching.per_cell={'true' if l_pcb else 'false'}"]
    if l_inst != "generic":
        common.append(f"instrument={l_inst}")
    if l_conf:
        common.append("optics.modality=confocal")
    est_gb = 0.0
    if l_inst == "vutara_vxl_biplane":       # the preset supplies the z-stack (11 stage positions x 2 planes) and the beads
        est_gb = l_frames * 22 * (l_fov / 0.1) ** 2 * 2 * 3 / 1e9
        st.info(f"Biplane 3D run: 22 planes 0.6 µm apart in every frame (11 stage positions x 2 planes), about {est_gb:.1f} GB of images "
                f"({l_frames} frames × 3 colours). Try 40-50 µm fields and 30-60 frames.")
    elif l_3d:
        px_um = load_config(REPO_ROOT / "configs" / "loci_demo.yaml")["optics"]["pixel_size_nm"] / 1000.0
        est_gb = l_frames * l_nz * (l_fov / px_um) ** 2 * 2 * 3 / 1e9
        zc = round(0.2 + (l_nz - 1) / 2 * l_dz, 3) if l_fid else "null"      # fiducial beads need the stack to reach the slide
        if l_fid:
            common += ["fiducials.enabled=true", f"fiducials.n_beads={l_nfid}"]
            st.info(f"The stack will cover z = 0.2 to {0.2 + (l_nz - 1) * l_dz:.1f} µm so that it reaches the beads on the slide; nuclei above that are cut off.")
        common += [f"acquisition.z_stack={{enabled: true, n_slices: {l_nz}, step_um: {l_dz}, center_um: {zc}, slice_time_s: 0.15, projection: max}}",
                   "geometry.z={nucleus_semi_axis_ratio: 1.0, z_center_um: 7.0, z_spread_um: 0.5, z_walk_um_per_frame: 0.05}"]
        st.info(f"3D run: about {est_gb:.1f} GB of images will be written ({l_frames} frames × {l_nz} planes × 3 colours).")
    if l_probes:      # the checkboxes used to be ignored: nothing was passed on
        import probe_tab  # noqa: E402
        common += probe_tab.overrides_for_movie()
    if l_tx:
        import transcription_tab  # noqa: E402
        common += transcription_tab.overrides_for_movie()
        kon = next((float(o.split("=", 1)[1]) for o in common if o.startswith("loci.transcription.params.k_on=")),
                   float(load_config(REPO_ROOT / "configs" / "loci_demo.yaml")["loci"]["transcription"]["params"]["k_on"]))
        common.append(f"loci.copies.transcription=[{{}}, {{k_on: {kon * l_kon2:.6g}}}]")      # the second copy's own burst rate
    if est_gb > 12:
        st.error("That z-stack run would need more than 12 GB; reduce the frames, planes or field of view.")
    elif l_src == "library":
        import library_tab  # noqa: E402
        picked = library_tab.overrides_for_movie(l_cells)
        if not picked:
            st.error("Open the **🗂 Library** tab first and choose a library (and optionally which simulations); "
                     "then run again.")
        else:
            launch(common + picked, config=REPO_ROOT / "configs" / "loci_library.yaml")
    else:
        launch(common, config=REPO_ROOT / "configs" / "loci_demo.yaml")

runs = list_runs()
if not runs:
    style.hero(st, "Sim Live Cell Analysis", "No movie runs yet. Open New simulation in the sidebar and press Run. "
                                                "The chromatin library can already be generated and monitored below.")
    style.tutorial_banner(st)
    import chromatin_tab  # noqa: E402
    import library_tab  # noqa: E402
    style.guide(st)
    t_tx, t_probe, t_lib, t_chrom = st.tabs(["⚡ Transcription", "🧪 Probes", "🗂 Library", "🧬 Chromatin"])
    with t_tx:
        import transcription_tab  # noqa: E402
        transcription_tab.render(None)
    with t_probe:
        import probe_tab  # noqa: E402
        probe_tab.render(None)
    with t_lib:
        library_tab.render()
    with t_chrom:
        st.fragment(chromatin_tab.render)(st)
    st.stop()
names = [r.name for r in runs]
if st.session_state.get("run") not in names:
    st.session_state["run"] = names[0]
st.sidebar.selectbox("Run to view", names, key="run", help="Every finished movie is listed, newest first. Picking one reloads the page and the tabs show that run.")
run_path = RUNS / st.session_state["run"]
R = load_run(str(run_path), (run_path / "stage7_validation" / "metrics.json").stat().st_mtime)
T = len(R["gt"])

# Only the open page is computed. st.tabs ran the code of all 14 tabs on every rerun (~20 s with warm caches, ~40 s cold), and a full
# rerun jumped back to the first tab; the page choice lives in session state, so it also survives reruns.
PAGES = {'movie': '🎞 Movie', 'metrics': '📊 Metrics', 'traj': '🧭 Trajectories', 'scan': '📈 Scans', 'cells': '🔬 Cells', 'spots': '🔎 Spot finding', 'img': '🖼 Images', 'cal': '🎯 Calibration', 'stage': '📍 Stage & fiducials', 'tx': '⚡ Transcription', 'ms2': '🧮 MS2 → Pol II', 'ep': '🔗 E–P curve', 'probe': '🧪 Probes', 'lib': '🗂 Library', 'chrom': '🧬 Chromatin', 'cfg': '⚙ Config'}
if st.session_state.get("page") not in PAGES.values():
    st.session_state["page"] = PAGES["movie"]
# pages that do not use the selected run (sweeps over many runs, the chromatin library, the E-P curve model): the run's summary and
# tracking scores are not shown above them (they used to be, which suggested they were related)
NOT_ABOUT_RUN = {PAGES[k] for k in ("scan", "ep", "lib", "chrom")}
about_run = st.session_state["page"] not in NOT_ABOUT_RUN

# ----------------------------------------------------------------------------- headline numbers
if about_run:
    style.hero(st, "Cell tracking: how well did we do?",
               f"Run {run_path.name} · {R['cells'].cell_id.nunique()} cell IDs · {T} frames · "
               f"{R['cfg']['optics']['pixel_size_nm']} nm/px")
else:
    style.hero(st, "Sim Live Cell Analysis", f"{st.session_state['page']}: this page does not depend on the selected run, so its summary and "
                                             "scores are shown on the run pages (🎞 Movie and the others) instead.")
style.tutorial_banner(st)
style.guide(st)
style.glossary(st)


def run_summary() -> None:
    """Plain-language description of what this run simulated, so the pictures and numbers below can be read in context."""
    cfg, cells = R["cfg"], R["cells"]
    lc = cfg.get("loci") or {}
    dt, n_t = cfg["acquisition"]["frame_interval_s"], T
    px = cfg["optics"]["pixel_size_nm"]
    fov = cfg["geometry"]["fov_um"]
    n0, n1 = cells[cells.t == 0].cell_id.nunique(), cells[cells.t == T - 1].cell_id.nunique()
    divs = cells[cells.parent_id > 0].cell_id.nunique()
    s3 = run_path / "stage3_microscopy" / "imaging_errors.json"
    if s3.exists():
        srcs = json.loads(s3.read_text())["sources"]
        n_on = sum(v["on"] for v in srcs.values())
        err_txt = f"{n_on} of {len(srcs)} sources on" if json.loads(s3.read_text()).get("master_switch") else "original model only"
    else:
        err_txt = "original model (older run)"
    items = [("Nuclei", f"{n0} → {n1}", f"{n0} nuclei at the start, {n1} at the end; {divs} formed by division. Each has a persistent true ID."),
             ("Movie", f"{n_t} frames · {n_t * dt / 60:.0f} min", f"one image every {dt:g} s"),
             ("Field of view", f"{fov[1]:g} × {fov[0]:g} µm", f"{int(fov[1] * 1000 / px)} × {int(fov[0] * 1000 / px)} pixels of {px} nm"),
             ("Nuclear radius", f"{cfg['geometry']['cell_radius_um']:g} µm", "typical size of a nucleus"),
             ("Image errors", err_txt, "see the 🖼 Images tab for what each source does to the pictures")]
    if lc:
        src = lc.get("library") if lc.get("source") == "library" else "stand-in motion (invented)"
        items += [("Loci", f"{lc['n_loci']} colours", f"locus 0 = promoter, locus 1 = enhancer; positions from: {src}"),
                  ("Probe binding", "on" if (lc.get("probes") or {}).get("enabled") else "off", "stochastic probe attachment sets the locus brightness"),
                  ("MS2 transcription", "on" if (lc.get("transcription") or {}).get("enabled") else "off",
                   "distance-dependent bursts of transcription produce a bright spot in the nuclear channel")]
        cp_f = run_path / "stage1_chromatin" / "copies.csv"
        if cp_f.exists():                      # several promoter-enhancer pairs per cell (loci.copies)
            ncp = pd.read_csv(cp_f).n_copies
            items.append(("Promoter-enhancer copies", f"{int(ncp.sum())} in {len(ncp)} cells",
                          f"{int((ncp > 1).sum())} cells have more than one pair; each copy has its own motion and its own bursts"))
        sp_f = run_path / "stage3_microscopy" / "stray_spots.csv"
        if sp_f.exists():                      # decoys (image error source stray_spots)
            sp = pd.read_csv(sp_f, usecols=["cell_id", "stray_id", "channel"])
            n_sp = sp.drop_duplicates().shape[0]
            items.append(("Stray spots", f"{n_sp}", "short-lived decoy spots inside the nuclei (all colours together) that the spot finder must ignore"))
    items += [("Segmentation", cfg["segmentation"]["method"], "finds the nuclei in every image"),
              ("Tracker", f"{cfg['tracking']['tracker']} ({cfg['tracking']['mode']})", "links the nuclei through time")]
    with st.expander("What was simulated in this run", expanded=True):
        st.caption("A summary of the selected run's settings. Hover a box for details.")
        style.stat_grid(st, items)
    with st.expander("Image errors at a glance: what each one does"):
        from simlive.stage3_microscopy import errors as ERR

        on = {k: v.get("on") for k, v in json.loads(s3.read_text())["sources"].items()} if s3.exists() else {}
        st.markdown("| | error | what it does |\n|---|---|---|\n" + "\n".join(
            f"| {'✅' if on.get(sid) else '·'} | **{ERR.SOURCES[sid]['title']}** | {ERR.BRIEF[sid]} |" for sid in ERR.ORDER))
        st.caption("✅ = on in this run. Values are placeholders until measured on your microscope. The 🖼 Images tab shows each one on the "
                   "picture, how much each changes it, and the full explanation.")


if about_run:
    run_summary()
    st.caption("Headline scores for the selected run. Both rows score the tracker against the true cell IDs: the first on masks from automatic "
               "segmentation (realistic), the second on perfect masks (isolates the linking error). 1.0 is perfect for CHOTA and LNK.")
    for v in ("auto_masks", "gt_masks"):
        m = R["metrics"][v]
        st.markdown(f"**{VARIANT_LABEL[v]}**")
        a, b, c, d = st.columns(4)
        a.metric("CHOTA", f"{m['CHOTAMetric']['CHOTA']:.3f}", help="Detection + trajectory association, 1 = perfect")
        b.metric("LNK", f"{m['CTCMetrics']['LNK']:.3f}", help="Cell Tracking Challenge linking score, 1 = perfect")
        c.metric("ID switches", m["Identity"]["id_switches"], help="Times a true cell changed track ID")
        d.metric("Identity kept", f"{100 * m['Identity']['identity_preserved_fraction']:.1f}%",
                 help="Fraction of cell-frames on the cell's main track ID")

page = st.segmented_control("Page", list(PAGES.values()), key="page", label_visibility="collapsed") or PAGES["movie"]

# ----------------------------------------------------------------------------- movie
@st.fragment
def movie_tab():
    variant = st.radio("Tracked on:", list(VARIANT_LABEL), format_func=VARIANT_LABEL.get, horizontal=True)
    if "frame" not in st.session_state:
        st.session_state["frame"] = 0
    st.session_state["frame"] = min(st.session_state["frame"], T - 1)
    errs = error_frames(R, variant)

    def go_prev_err():
        prev = [f for f in errs if f < st.session_state["frame"]]
        if prev:
            st.session_state["frame"] = prev[-1]

    def go_next_err():
        nxt = [f for f in errs if f > st.session_state["frame"]]
        if nxt:
            st.session_state["frame"] = nxt[0]

    b0, b1, b2, b3, b4 = st.columns([1, 1, 2, 2, 3])
    b0.button("◀", help="Previous frame", on_click=lambda: st.session_state.update(frame=max(0, st.session_state["frame"] - 1)))
    b1.button("▶", help="Next frame", on_click=lambda: st.session_state.update(frame=min(T - 1, st.session_state["frame"] + 1)))
    b2.button("⏮ Previous error", on_click=go_prev_err, disabled=not errs)
    b3.button("Next error ⏭", on_click=go_next_err, disabled=not errs, type="primary")
    show_img = b4.checkbox("Also show raw image panel", value=False, help="Adds the camera image the segmentation and tracker actually see (nuclear channel, including all image errors). All colour channels, the truth behind them and an error-free version are in the 🖼 Images tab.")
    t = st.slider("Frame", 0, T - 1, key="frame")
    st.caption(f"{len(errs)} of {T} frames contain an error: "
               + (", ".join(map(str, errs[:40])) + (" …" if len(errs) > 40 else "") if errs else "none"))

    # drawn with numpy/PIL like the in-browser player (~50 ms) instead of a matplotlib figure (~2.5 s per frame change)
    from fastview import movie_frame  # noqa: E402

    stt = movie_state(str(run_path), (run_path / "stage7_validation" / "metrics.json").stat().st_mtime, variant)
    st.image(movie_frame(R, variant, t, stt, show_image=show_img, target_w=900 if not show_img else 640), width="stretch")
    mt = R["v"][variant]["matches"]
    mt = mt[mt.t == t]
    n_lost = int((mt.pred_id == 0).sum())
    ev_t = R["v"][variant]["events"][R["v"][variant]["events"].t == t]
    trk_t = R["v"][variant]["trk"][t]
    n_nogt = len([p for p in np.unique(trk_t) if p > 0 and p not in set(mt.pred_id)])

    if len(ev_t) or n_lost or n_nogt:
        st.error(f"**Errors in frame {t}:** {len(ev_t)} identity switch(es), {n_lost} true cell(s) missed by the masks, "
                 f"{n_nogt} false-positive mask(s).")
        for r in ev_t.itertuples():
            par = R["v"][variant]["parent_of"].get(r.new_pred_id, 0)
            why = (f" The tracker treated this as a **division** of track {par} (a false division unless the cell really divided)."
                   if par > 0 else " The tracker lost the link and started a new track (or swapped it with a neighbour).")
            st.write(f"🔴 True cell **{r.gt_id}** was track **{r.old_pred_id}** in the previous frame and is now "
                     f"track **{r.new_pred_id}**.{why}")
    else:
        st.success(f"Frame {t}: no errors. Every true cell kept its track ID.")
    with st.expander("How to read the pictures"):
        st.markdown(
            "- **Left (TRUE cells):** the simulation's ground truth. Each true cell has its own color and ID number.\n"
            "- **Right (TRACKED cells):** what the tracker produced, with the tracker's own track numbers. A track is "
            "colored by the true cell it mostly follows, so *matching colors on both sides = tracked correctly*.\n"
            "- **Red circle + red label = an identity switch happening in this frame:** the cell had one track ID in "
            "the previous frame and a different one now (the tracker broke the track or swapped two cells).\n"
            "- **Yellow outline (left):** the segmentation missed this true cell. **Purple outline / grey (right):** a "
            "mask with no true cell under it (false positive).\n"
            "- Use **Next error ⏭** to jump to frames where something went wrong.")
    ev = R["v"][variant]["events"]
    st.markdown("**Identity switches over time** (each bar = switches at that frame)")
    st.bar_chart(ev.groupby("t").size().reindex(range(T), fill_value=0))

# ----------------------------------------------------------------------------- metrics
@st.fragment
def metrics_tab():
    def words(v):
        m = R["metrics"][v]
        return (f"found {100 * m['CTCMetrics']['DET']:.1f}% of the nuclei (DET), linked {100 * m['CTCMetrics']['LNK']:.1f}% of the links correctly "
                f"(LNK), and kept the right ID in {100 * m['Identity']['identity_preserved_fraction']:.1f}% of cell-frames with "
                f"{m['Identity']['id_switches']} identity switch(es) affecting {m['Identity']['cells_with_any_switch']} of "
                f"{m['Identity']['n_gt_cells']} cells")
    st.info(f"**In words.** On automatic segmentation (what you would really get) the tracker {words('auto_masks')}. On perfect masks, where only "
            f"the linking can go wrong, it {words('gt_masks')}. Any gap between the two is caused by the segmentation, not the tracker.")
    rows = {}
    for v in ("auto_masks", "gt_masks"):
        flat = {}
        for grp, vals in R["metrics"][v].items():
            for k, x in vals.items():
                flat[f"{grp}.{k}"] = x
        rows[VARIANT_LABEL[v]] = flat
    st.dataframe(pd.DataFrame(rows), width="stretch")
    with st.expander("What do these numbers mean?"):
        st.markdown("""
**Matching.** A true cell counts as found if one predicted mask covers >50% of it. *FN nodes* = missed true cells,
*FP nodes* = predicted cells with no true cell, *NS nodes* = one mask covering several true cells.
**Links** connect a cell to itself in the next frame (or a parent to a daughter). *FN edges* = true links the tracker
missed, *FP edges* = links it invented (a swap or wrong merge), *WS edges* = wrong link type (division vs continuation).

**AOGM** = 5·NS + 10·FN nodes + 1·FP nodes + 1.5·FN edges + 1·FP edges + 1·WS edges (Cell Tracking Challenge weights).
**TRA / DET / LNK** = 1 − AOGM-cost ÷ (cost of building the truth from scratch), using all errors / node errors / link
errors only. They saturate near 1, so look at the others too. **CHOTA** blends detection accuracy and
trajectory-association accuracy. **Track purity** = how much of each predicted track follows one true cell;
**target effectiveness** = how much of each true cell's life is covered by one track.

**Identity** (computed here): *id_switches* = times a true cell's matched track ID changed between consecutive frames;
*identity_preserved_fraction* = share of cell-frames carrying that cell's most common track ID.""")
    v = st.selectbox("Per-cell identity table for:", list(VARIANT_LABEL), format_func=VARIANT_LABEL.get)
    st.dataframe(R["v"][v]["per_cell"].sort_values("id_switches", ascending=False), hide_index=True,
                 width="stretch")
    propagation_view()


def propagation_view():
    """Stage 7b: the locus results read through the tracker's IDs vs through the true IDs (scores.json from the pipeline)."""
    st.markdown("#### Do tracking errors reach the locus results? (stage 7b)")
    f = run_path / "stage6_analysis" / "scores.json"
    sc = json.loads(f.read_text()) if f.exists() else {}
    prop = sc.get("propagation") or {}
    if not prop:
        st.caption("Not available for this run: it has no loci, or it was made before stage 7b (2026-10-15), or tracking was skipped.")
        return
    rows = []

    def row(label, s, extra=None):
        if not s:
            return
        rows.append({"loci read through": label, "found": s.get("detection_rate"), "wrong pick (> 0.5 µm)": s.get("frac_far"),
                     "on the other copy": s.get("frac_on_other_copy"), "on a stray spot": s.get("frac_on_stray"),
                     "median error (nm)": 1000 * s["median_error_um"] if s.get("median_error_um") is not None else None,
                     "rms error (nm)": 1000 * s["rms_error_um"] if s.get("rms_error_um") is not None else None,
                     "on mixed tracks": (extra or {}).get("mixed_track_fraction", np.nan), "attributed": (extra or {}).get("attributed_fraction", np.nan)})
    row("true cell IDs", sc.get("truth"))
    row("true cell IDs, calibrated", sc.get("truth_calibrated"))
    for src, d in prop.items():
        name = {"tracked_auto_masks": "tracker IDs (automatic masks)", "tracked_gt_masks": "tracker IDs (perfect masks)"}.get(src, src)
        row(name, d.get("uncalibrated"), d.get("uncalibrated"))
        row(name + ", calibrated", d.get("calibrated"), d.get("calibrated"))
    tab = pd.DataFrame(rows)
    st.dataframe(tab, hide_index=True, width="stretch",
                 column_config={c: st.column_config.NumberColumn(format="%.3f") for c in tab.columns if c not in ("loci read through",)
                                and "nm" not in c} | {c: st.column_config.NumberColumn(format="%.0f") for c in tab.columns if "nm" in c})
    st.caption("Every locus detection of a tracked cell is assigned to the true cell its tracker label covered most in that frame, then scored like the "
               "true-ID analysis. A gap between a 'tracker IDs' row and the 'true cell IDs' row is what tracking (and the crops it gives) costs the locus "
               "results. 'On mixed tracks' = share of detections on a tracker label that stood for two true cells at different times (an identity "
               "switch); 'attributed' = share that could be given to a true cell at all.")

# ----------------------------------------------------------------------------- trajectories
@st.fragment
def traj_tab():
    v = st.radio("Tracked on:", list(VARIANT_LABEL), format_func=VARIANT_LABEL.get, horizontal=True, key="trajv")
    fig = trajectory_figure(R, v)
    st.pyplot(fig, width="stretch")
    plt.close(fig)
    st.caption("Left: where the cells went and where the tracker swapped two identities. Middle and right: the same switches against everything "
               "else. If the red distribution sits left of the blue one in the middle panel, switches happen where nuclei touch (crowding); "
               "if it sits right of it in the right panel, they happen when a nucleus moves far between frames (speed). The Scans page shows "
               "how the error rate changes when the speed is varied over many runs.")

if page == PAGES["cfg"]:
    style.intro(st, "The exact, fully resolved settings this run was made with (every default filled in), plus where its files are.",
                "Copy it to a new file under configs/ to repeat or modify the run from a terminal. The same config and seed always give the same run.")
    SECTION_HELP = {"acquisition": "frame count, frame interval and exposure time", "geometry": "field of view, nuclear size and shape",
                    "cells": "number of cells and division", "motion": "how nuclei move", "optics": "the nuclear channel's microscope and camera",
                    "nucleus_texture": "chromatin-like texture and dark nucleoli inside nuclei",
                    "loci": "the two labelled loci: where their motion comes from, brightness, probes and transcription",
                    "imaging_errors": "the sources of image error and their settings (🖼 Images tab)",
                    "isolation": "how single-cell movies are cut out", "locus_analysis": "settings of the locus spot finder (stage 6; 🔎 Spot finding tab)",
                    "segmentation": "finding nuclei in each image", "tracking": "linking nuclei through time"}
    st.markdown("**Settings by section**")
    for sec, val in R["cfg"].items():
        if isinstance(val, dict):
            with st.expander(f"{sec}" + (f" · {SECTION_HELP[sec]}" if sec in SECTION_HELP else "")):
                st.code(yaml.safe_dump(val, sort_keys=False), language="yaml")
    with st.expander("The whole file (copy this to repeat the run)"):
        st.code(yaml.safe_dump(R["cfg"], sort_keys=False), language="yaml")
    st.caption(f"Files for this run: {run_path}")

# ----------------------------------------------------------------------------- scans
SCAN_METRICS = {"CHOTA": "CHOTA (higher is better)", "LNK": "LNK (higher is better)",
                "target_eff": "Target effectiveness (higher is better)", "id_switches": "ID switches (lower is better)",
                "identity_kept": "Identity kept (higher is better)", "DET": "DET (higher is better)",
                "TRA": "TRA (higher is better)"}
@st.fragment
def scan_tab():
    scans = sorted((RUNS.parent / "sweeps").glob("*/results.csv"), key=lambda p: p.stat().st_mtime, reverse=True)
    if not scans:
        st.info("No scans yet. Run one from a terminal, e.g.\n\n"
                "`scripts\\run.cmd python scripts\\sweep.py --name speed --seeds 1-5 --grid motion.speed_scale=1,0.5,0.25`")
    else:
        sname = st.selectbox("Scan", [p.parent.name for p in scans])
        sdf = pd.read_csv(RUNS.parent / "sweeps" / sname / "results.csv")
        tracking = all(m in sdf.columns for m in SCAN_METRICS) and "masks" in sdf.columns
        if tracking:                                    # scripts/sweep.py: tracking metrics, scored on two kinds of masks
            metrics = dict(SCAN_METRICS)
            params = [c for c in sdf.columns if c not in {"seed", "masks", "run", *SCAN_METRICS}]
        else:                                           # any other sweep (e.g. scripts/sweep_ms2_brightness.py): find settings vs results
            # the sweep scripts write: varied settings, seed, [masks], run, then the results
            cols = list(sdf.columns)
            at_run = cols.index("run") if "run" in cols else len(cols)
            params = [c for c in cols[:at_run] if c not in {"seed", "masks"} and sdf[c].nunique() > 1]
            metrics = {c: c for c in cols[at_run + 1:] if c != "seconds" and pd.api.types.is_numeric_dtype(sdf[c])}
        n_seeds = sdf.seed.nunique() if "seed" in sdf else 1
        n_runs = sdf["run"].nunique() if "run" in sdf else len(sdf)
        st.caption(f"{n_runs} runs ({n_seeds} seeds per setting). Lines = mean over seeds, bars = ± 1 standard "
                   "deviation across seeds, dots = individual seeds. Differences smaller than the bars are not reliable. "
                   "Every setting has one role: the x axis, the colour of the lines, a separate panel, or held at one value (choose below).")
        c1, c3 = st.columns(2)
        metric = c1.selectbox("Metric", list(metrics), format_func=metrics.get)
        masks_sel = c3.radio("Masks", ["auto_masks", "gt_masks", "both"], horizontal=True,
                             format_func={"auto_masks": "Automatic segmentation", "gt_masks": "Ground-truth masks",
                                          "both": "Both"}.get) if tracking else "both"
        if not params:
            st.warning("This scan has no varied settings to plot.")
        else:
            d = sdf if masks_sel == "both" else sdf[sdf.masks == masks_sel]
            settings = params + (["masks"] if masks_sel == "both" and tracking else [])
            roles = sweep_plot.controls(st, d, settings, f"scan_{sname}_{masks_sel}")                # x axis / colour of lines / panels / held fixed
            xcol = roles["xcol"]
            group_cols = [c for c in settings if c != xcol]
            fig = sweep_plot.draw(d, ycol=metric, ylabel=metrics[metric], **roles)
            st.pyplot(fig, width="stretch")
            plt.close(fig)
            summary = d.groupby(group_cols + [xcol])[list(metrics)].agg(["mean", "std"]).round(3)
            with st.expander("Table (mean and standard deviation over seeds)"):
                st.dataframe(summary, width="stretch")

# ----------------------------------------------------------------------------- single cells
import cells_tab  # noqa: E402  (app/cells_tab.py)
from fastview import movie_frames  # noqa: E402
from player import show_player  # noqa: E402

@st.fragment
def cells_frag():
    cells_tab.render(st, run_path, R["cfg"])


@st.cache_resource(show_spinner=False, max_entries=4)
def cached_movie(path: str, stamp: float, variant: str, show_image: bool):
    """Pre-render every frame once (numpy/PIL, fast) for the in-browser player."""
    return movie_frames(load_run(path, stamp), variant, show_image)


@st.fragment
def movie_player():
    with st.expander("▶ Play the movie (smooth, runs in your browser)", expanded=st.session_state.get("mv_play", False)):
        st.caption("Pre-renders every frame once, then plays in your browser with no waiting between frames. "
                   "Space = play/pause, arrow keys = step. Red circles mark identity switches.")
        c1, c2, c3 = st.columns([2, 2, 3])
        on = c1.toggle("Prepare player", key="mv_play", help="Takes a few seconds the first time for each run")
        pv = c2.radio("Tracked on", list(VARIANT_LABEL), format_func=lambda v: "Automatic masks" if v == "auto_masks" else "Ground-truth masks",
                      key="mv_play_var", horizontal=True)
        raw = c3.checkbox("Also show the raw image", False, key="mv_play_raw")
        if on:
            with st.spinner("Rendering frames…"):
                frames, labels = cached_movie(str(run_path), (run_path / "stage7_validation" / "metrics.json").stat().st_mtime,
                                              pv, raw)
            show_player(frames, labels, fps=8, key="movie")


if page == PAGES["movie"]:
    style.intro(st, "The simulated movie with the true cells on the left and the tracker's result on the right. Matching colours mean a cell "
                    "was followed correctly; red circles mark identity switches.",
                "Press Play (smooth, in your browser) or drag the frame slider. 'Next error' jumps to the next frame where something went wrong. "
                "Switch between tracking on automatic masks (realistic) and on ground-truth masks (linking error only).")
    movie_player()
    movie_tab()
if page == PAGES["metrics"]:
    style.intro(st, "Every tracking score for this run, plus a per-cell table of identity switches.",
                "Compare the two columns: the gap between automatic and ground-truth masks is the error caused by segmentation. "
                "Open 'What do these numbers mean?' for definitions. Single runs are not evidence: use 📈 Scans for several seeds.")
    metrics_tab()
if page == PAGES["traj"]:
    style.intro(st, "The true path of every cell (coloured) against the paths the tracker built (white dashed); red crosses mark identity switches. "
                    "Two histograms ask why: were the switches where nuclei crowd, or where they moved far between frames?",
                "Look for places where a dashed line jumps between coloured paths: that is a swap. Then compare the red and blue histograms. "
                "Choose which tracker result to compare.")
    traj_tab()
if page == PAGES["scan"]:
    style.intro(st, "Results of parameter sweeps (many seeds per setting) saved by scripts/sweep.py, so conclusions rest on more than one run.",
                "Choose a scan, a metric, the x axis and which masks to score. Expect large seed-to-seed spread in ID switches; compare conditions over at least 5 seeds.")
    scan_tab()
if page == PAGES["cells"]:
    cells_frag()


@st.fragment
def images_frag():
    import images_tab  # noqa: E402  (app/images_tab.py)
    images_tab.render(st, run_path, R)


@st.fragment
def calibration_frag():
    import calibration_tab  # noqa: E402  (app/calibration_tab.py)
    calibration_tab.render(st, run_path, R)


@st.fragment
def spots_frag():
    import spots_tab  # noqa: E402  (app/spots_tab.py)
    spots_tab.render(st, run_path, R)


if page == PAGES["spots"]:
    spots_frag()
if page == PAGES["img"]:
    images_frag()
if page == PAGES["cal"]:
    calibration_frag()


@st.fragment
def stage_frag():
    import stage_tab  # noqa: E402  (app/stage_tab.py)
    stage_tab.render(st, run_path, R)


if page == PAGES["stage"]:
    stage_frag()

import chromatin_tab  # noqa: E402  (app/chromatin_tab.py)
import library_tab  # noqa: E402  (app/library_tab.py)


@st.fragment
def chrom_frag():
    chromatin_tab.render(st)


if page == PAGES["tx"]:
    import transcription_tab  # noqa: E402  (app/transcription_tab.py)
    transcription_tab.render(run_path)
if page == PAGES["probe"]:
    import probe_tab  # noqa: E402  (app/probe_tab.py)
    probe_tab.render(run_path)
if page == PAGES["lib"]:
    library_tab.render()
if page == PAGES["chrom"]:
    chrom_frag()


@st.fragment
def ms2_frag():
    import ms2_tab  # noqa: E402  (app/ms2_tab.py)
    ms2_tab.render(st, run_path, R)


if page == PAGES["ms2"]:
    ms2_frag()


if page == PAGES["ep"]:
    import ep_tab  # noqa: E402  (app/ep_tab.py)

    @st.fragment
    def ep_frag():
        ep_tab.render(st)
    ep_frag()
