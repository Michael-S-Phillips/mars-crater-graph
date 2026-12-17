# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project

`mcgraph` builds a directed superposition (relative-age) graph of Mars impact craters from the Robbins and Hynek (2012) catalog (2020 release), plus a static HTML/JS map explorer. `README.md` is the authoritative description of the method, results, and validation. Its numbers (edge counts, agreement percentages) are taken from `outputs/summary.json` and `outputs/validation.json`; if the pipeline is rerun, update the README, `CITATION.cff`, and `.zenodo.json` to match.

## Python environment

The base Anaconda Python (`~/anaconda3/bin/python3`) cannot import scipy (missing `libgfortran.5.dylib`). The `sentinel` conda env runs the tests but has no `pyarrow`, so pipeline steps that read or write parquet need an env with everything in `requirements.txt`. `rasterio` is optional (`GeoTiffDEM` and the chip-extraction scripts only).

`~/anaconda3/envs/earth-engine/bin/python` has `pyarrow`, `rasterio`, and `geopandas`; it ran `build_graph.py`, `validate.py`, the degradation fits, and all the MESA scripts. Set `OMP_NUM_THREADS=1` when a script starts several processes.

## Commands

Tests are plain functions run as a script (pytest is not required):

```bash
~/anaconda3/envs/sentinel/bin/python tests/test_core.py
# single test
~/anaconda3/envs/sentinel/bin/python -c "import sys; sys.path.insert(0,'tests'); import test_core as t; t.test_frac_circle_inside()"
```

The full pipeline is in the README under "Running the pipeline". It runs in order: `run_evidence.py` → `build_graph.py` → `validate.py` → `make_figures.py` → `export_explorer.py` → (`make_tiles.py`) → `build_public_explorer.py`. The pipeline needs external inputs that are not in the repo: the Robbins catalog CSV, the MOLA MEGDR 128 ppd tiles, the SIM 3292 geology shapefile, and the THEMIS and HRSC-MOLA mosaics for tiles. Scripts import `mcgraph` by inserting the repo root into `sys.path`; there is no installable package.

## Architecture and data flow

- `work/` (gitignored) holds intermediates: `catalog.parquet`, `pairs_evidence.parquet`, and the `mola128_global.i2` memmap mosaic built once from the 16 MEGDR tiles.
- `mcgraph/pairs.py` finds neighbors within 3 r of the larger crater using a cKDTree on unit vectors, then classifies each pair as `contain` / `overlap` / `touch` / `ejecta_zone`. Pairs are stored as `big`/`small` node indices.
- `mcgraph/evidence.py` orients `overlap` pairs. **Vote sign convention: +1 = the smaller crater is younger, −1 = the larger crater is younger, 0 = undecided.** E1 = MOLA rim-prominence continuity (`topo_*`), E2 = `ARC_IMG` rim-arc completeness (`arc_*`). E3 = `DEG_RIM` degradation is used only for validation and must never orient edges. `combine()` merges the votes and sets the confidence.
- `mcgraph/graph.py`: **edges point older → younger.** `edge_table(pairs, min_conf)` filters by confidence (`high` > `medium` > `low`). The default is `medium`, which excludes topography-only edges (`low`), possible basin rings, and near-concentric duplicates. It also computes `break_cycles`, node metrics (`depth`, `height`, transitive counts, components), and the Hasse diagram (transitive reduction).
- Node indices are row positions in the catalog. Public outputs are also keyed by Robbins `CRATER_ID`; keep both columns when changing exports.
- `mcgraph/mesa.py` (`MesaDEM`) reads MESA v1, the 18 m global DEM predicted from CTX images, by streaming tiles from the remote GeoTIFF into a cache in `work/mesa/tiles/`. Level L has 18·2^L m pixels. `mcgraph/depth.py` recenters craters and measures depths on any DEM.
- `mcgraph/style.py` holds the figure colors ("rust and teal"). Every figure script imports them from there; do not put hex colors in a figure script. The explorer page has its own colors.
- `mcgraph/units.py`: host geologic units are attributes only, never edges (see README "Limitations").

### MESA and secondary-crater analyses

These are separate from the published results. They write only to `outputs/mesa/`, `outputs/secondaries/`, and `figures/mesa/`, and each output folder has a `SUMMARY.md`.

- Use MESA only for craters ≥3 km. Smaller craters are too shallow in it (`outputs/mesa/VALIDATION.md`).
- MESA rims sit 0.21 km west and 0.17 km south of the catalog centers. `scripts/mesa/run_evidence_mesa.py` applies this offset by default (`--centers offset`).
- Order for the MESA rerun: `run_evidence_mesa.py` → `build_graph.py` and `validate.py` with `--out outputs/mesa` → `measure_depths.py` → `fresh_envelope.py`, `compare_graph.py`, `compare_crosscut.py`, `make_mesa_figures.py`. The evidence step saves its progress in `work/mesa/run/` and resumes if stopped; delete the `e1_*parts` folders there after changing the test.
- The project is split into two papers: the graph, its validation, ages, and chain depth (paper 1), and crater degradation (paper 2). `scripts/paper2/` and `figures/paper2/` hold figures that differ between the two. Paper 1's 30% rim-loss chain depths are in `outputs/paper_split/`.
- Crater depth and the late degradation rate depend on latitude (`outputs/latitude/SUMMARY.md`). Fit degradation in latitude bands with `sim_score_fit.py --lat LO,HI --area-n AREA`; a fit to all latitudes mixes different rates.
- Paper 2 reports the fit within 30° of the equator (`outputs/equatorial/SUMMARY.md`, κ_late 10–20 m²/Myr). Poleward of 30°, treat missing crater depth as fill, not erosion. `scripts/paper2/make_equatorial_figures.py` draws its Figures 2–5.
- `scripts/validation/` builds and scores a blind image check for human raters. Its answer key is `work/blind/KEY_do_not_open.csv`; do not show it, or per-pair graph answers, to anyone who may rate.
- `sim_score_fit.py` and `kite_crosscut_test.py` take `--depths` and `--d0c` for other depth tables and fresh-depth envelopes. Their defaults reproduce the published results.

### Explorer build

- `explorer/page.html` is the **source** page. `scripts/export_explorer.py` writes `explorer/data/{nodes,edges,unlinked,meta}.json` and `relief.jpg` from `outputs/`.
- `scripts/build_public_explorer.py` (standard library only) generates `explorer/index.html`, `explorer/data/mcg_data.js`, the root `index.html` redirect, `.nojekyll`, and `dist/mars_crater_graph_explorer.html`, which has the data inlined. Edit `page.html` and rebuild; do not hand-edit the generated files.
- The built pages load data through `<script src="data/mcg_data.js">` because `fetch()` of JSON is blocked from `file://`. That is why `page.html` alone does not run from disk.
- Tiles: `explorer/tiles/{themis,relief}/<z>/...jpg`, cut by `make_tiles.py`. THEMIS level 5 (~750 MB) is local only. The page detects missing levels and falls back to the level below.

## Release and publishing constraints

`CLAUDE_CODE_RELEASE_PROMPT.md` is the step-by-step plan for publishing to GitHub, GitHub Pages, and Zenodo; follow it, including its **[ask]** checkpoints, when doing release work. Constraints that apply to any git work here:

- The folder sits on an external drive (`/Volumes/Fangorn`), where macOS writes `._*` and `.DS_Store` files. Never commit them, and set `git config core.fileMode false` in every repo.
- `main` holds the code, outputs, and built explorer **without** `explorer/tiles/`. The website (page, `mcg_data.js`, `relief.jpg`, and tile levels 0–4) goes on a separate `gh-pages` branch, built in a working copy on the internal disk and pushed in batches of ≤ ~250 MB.
- Do not use Git LFS (Pages does not serve LFS files). Check that no staged file exceeds 50 MB (GitHub rejects files over 100 MB).
- `explorer.zip` (~1.4 GB) is a hand-made archive and not part of the release.
- Do not delete, move, or rename files unless a release step says to. Never force-push or rewrite remote history.
- Once the DOI and repository URL exist, rebuild with `build_public_explorer.py --repo ... --doi ... --tiles-url <site>/explorer/tiles` so the footers and the single-file build link to them.
