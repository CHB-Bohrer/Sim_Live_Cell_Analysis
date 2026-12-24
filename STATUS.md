# Status

**Project:** Sim Live Cell Analysis. Simulated live-cell movies of chromatin loci with known ground truth, used to measure how much each step of the analysis gets wrong.
**Updated:** 2026-12-24 (stage states as of the 2026-11-10 improvement pass)

This is the short front page. Rules for every session are in `CLAUDE.md`; the detailed record, with every finding and gotcha, is in `docs/notes/`.

## Where things stand
- Built: cell motion (stage 2), microscope image model with 28 switchable error sources, 3D z-stacks, biplane and calibration (stage 3), Cellpose + Trackastra tracking (stage 4), per-cell isolation (stage 5a), tracking metrics and error propagation for 2D (stage 7).
- Stand-ins: stage 6 is a measured placeholder (DoG + Viterbi spot finder, MS2 trace, Pol II deconvolution) until the owner's own analysis replaces it.
- Chromatin: polychrom engine validated (11 of 12 checks; insulation 1.36-fold against a 1.5 target, left as an honest miss). Both 100-simulation libraries are finished: loop extrusion and plain polymer.
- Nearly every instrument, probe, MS2 and polymer-calibration number is a placeholder or an assumption, not a measurement.
- Design document `docs/paper/sim-live-paper.pdf`: 30 pages, seven generated checks, all passing at 2026-12-22.
- Tests: 225 CPU + 7 GPU at 2026-11-10 (not re-run since; they need the pinned env on the PC). Every push is byte-compiled on GitHub (`syntax` workflow, since 2026-12-22). Narrated tutorial: 38 scenes; newest movie on GitHub: release `tutorial-video-2026-10-25` (the 2026-11-26 render was never uploaded, see Waiting on the owner).

## Paths
Paths come from `local_paths.yaml` (repo root, per PC, gitignored; template `local_paths.example.yaml`). To relocate Dropbox folders, edit that file and run the check: `scripts\run.cmd python tools\paths.py --check`. After the planned Dropbox reorganization: set `project_dropbox` to `{dropbox_root}/Projects/Sim_Live_Cell_Analysis` and delete the three `simulation_data` lines (or copy the example file over it), and remove the Windows user variable `SIMLIVE_DATA`, which overrides the file.

## Last session
- 2026-12-22 (auto; cloud session, the owner asked for every project to be moved forward): design document gained the generated check `lef1d` for the 1D loop-extrusion engine: loop size at release against the exact geometric law at three lifetimes, and the convergent-anchor, border and no-overlap rules (passes; new Figure 2). All seven checks were re-run at commit 5867b64 and pass with unchanged results. Stale statements fixed: the plain-polymer library is finished; `src/simlive/io` is now covered by a section. PDF rebuilt in the cloud with system Chrome (`CHROMIUM_PATH`). The website copy of the tutorial had no recorded clips, so visitors heard the browser's built-in voice; clips are now recorded and published in the website repo (details: `docs/notes/tutorial.md`).
- 2026-12-18: every path outside the repo now goes through `local_paths.yaml` + `tools/paths.py`; `tools/paths.py --check` added; no data moved. The plain-polymer library (`chromatin/polymer`) is complete, 100 of 100.

## Next
- [auto] On the PC (owner's go-ahead 2026-12-24: "get the GPUs in use"; the PC has two now): note both cards from `nvidia-smi` in `CLAUDE.md` (Environment still says one RTX 3090), then `scripts\run_tests.cmd` (225 CPU + 7 GPU tests, not re-run since 2026-11-10) and `scripts\run.cmd python tools\paths.py --check`. Running OpenMM and PyTorch at the same time, one per card, would change the "never concurrently" rule: try it on a short run and ask the owner before changing the rule.
- [auto] Design document: a generated check for cell motion (stage 2) against the exact free-diffusion MSD; Sections 4 and 6 have no generated check yet.
- [ask] Design document, decision D01: the reason for simulating chromatin as a separate library is not in the notes. What was it?
- [ask] Re-make and publish the tutorial MP4 (pictures changed slightly on 2026-11-10).
- [ask] The plain-polymer library is finished but nothing uses it yet: which comparison should it feed first (extrusion against no extrusion in the E-P curve, or the calibration)?

## Waiting on the owner
- The 2026-11-26 movie was never uploaded: GitHub has no release `tutorial-video-2026-11-26`, not even a draft, so the links to it answered 404. On 2026-12-22 `README.md`, `status.json`, the dashboard banner (`app/style.py`) and `docs/tutorial/README.md` were pointed back to `tutorial-video-2026-10-25`, the newest release that exists. To publish the newer movie, upload `video_2026-11-26/release` from the PC under that tag (the owner's OK is needed), then move the four links forward.
- Measured values for the placeholders: MS2 brightness, instrument and camera, probe kinetics, stray-spot rate, wrong-pick share.
- A measured locus MSD for the polymer calibration, and a real movie with some tracked cells.
- Which meaning of nucleus "steadiness"; whether loops should live longer; whether a surrogate distance process should cover movies over 61 min.

## Where to look
- `CLAUDE.md`: rules for every session. `docs/notes/`: detailed record by topic. `README.md`: how to run everything.
- `docs/paper/sim-live-paper.pdf`: how it works and why. `docs/ARCHITECTURE.md`: pipeline diagrams. `docs/tutorial/index.html`: narrated tutorial.
- `src/simlive/stageN_*`: one subpackage per pipeline stage. `status.json`: public status page.
