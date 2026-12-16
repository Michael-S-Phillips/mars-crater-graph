# Crater depth, degradation rate, and the crosscut test by latitude

December 16, 2026. These results change no published output. Bands are in absolute latitude, and all values are for Noachian units unless noted.

## Results

1. **Craters 3–10 km across are deepest within 30° of the equator.** Median d/D of 3–5 km craters is 0.090 within 30°, 0.050 at 30–50°, and 0.022 poleward of 50° on MESA (0.092, 0.046, and 0.019 on MOLA). The decline starts near 30° in both hemispheres. At 20–50 km the medians differ by 8% or less.
2. **Poleward of 30°, small craters lose far more depth than rim height, which indicates floor fill.** At 40–50°, 5–10 km craters have 0.49 of the equatorial median depth and 0.87 of the equatorial median rim height. Diffusion would lower both. Ice deposited at high obliquity is a likely source of the fill.
3. **The late diffusivity within 30° is 10–20 m²/Myr.** The same fit gives 200 m²/Myr at 30–50° and 800 m²/Myr poleward of 50°, where it describes fill and is not an erosion rate. The published 70–100 m²/Myr is a fit to all latitudes together and describes none of the three bands.
4. **The crosscut contrast is strongest near the equator.** The younger crater is relatively deeper in 84% of pairs within 30° (95% interval 81–86%), 77% at 30–50° (73–81%), and 72–73% poleward of 50° (67–79%). The diffusion model predicts 57–60%, 59–60%, and 51–55%. Latitude does not explain the misfit.

![Latitude](../../figures/latitude/fig_latitude.png)

## Degradation fits

| Band | Depths | κ_late with scores (m²/Myr) | κ_late without scores | Late loss, 10 km crater (nm/yr) |
| --- | --- | --- | --- | --- |
| 0–30° | MOLA ≥5 km | 10 | 1 | 7.4 |
| 0–30° | MESA ≥3 km | 20 | 50 | 6.2 |
| 0–15° | MOLA ≥5 km | 10 | 3 | 7.4 |
| 15–30° | MOLA ≥5 km | 10 | 3 | 7.4 |
| 30–50° | MOLA ≥5 km | 200 | 400 | 40 |
| 30–50° | MESA ≥3 km | 200 | 400 | 56 |
| 30–40° | MOLA ≥5 km | 50 | 300 | 22 |
| 40–50° | MOLA ≥5 km | 800 | 800 | 101 |
| >50° | MOLA ≥5 km | 800 | 800 | 101 |
| >50° | MESA ≥3 km | ≥800 (end of grid) | ≥800 | ≥130 |
| All latitudes | MOLA, MESA | 70–100 | 0.3 to ≥200 | 19–30 |

- With the clamped score calibration, the 0–30° fits give 3 (MOLA) and 10 m²/Myr (MESA), and the 30–50° fit gives 70 (MOLA).
- The early diffusivity within 30° is 0.6×10⁵ (MOLA) and 1.6×10⁵ m²/Myr (MESA).
- Each band uses its own crater counts, Noachian area, and score calibration. The fresh-depth relation is the global one.
- The fit poleward of 50° has the largest score misfit (24,471, against 2,644 within 30°). At 0.3–0.4 of the fresh depth, the median rim score is 0.09 within 30°, 0.18 at 30–50°, and 0.35 poleward of 50°, so shallow craters have sharper rims at higher latitude.

## Fill or erosion

Median depth and rim height on MESA, as a fraction of the 0–30° median (`fill_test.py`, `fill_test.json`):

| Diameter | 30–40°: depth, rim | 40–50°: depth, rim | >50°: depth, rim | Depth missing at 40–50° |
| --- | --- | --- | --- | --- |
| 3–5 km | 0.75, 0.87 | 0.41, 0.70 | 0.24, 0.39 | 192 m |
| 5–10 km | 0.73, 0.92 | 0.49, 0.87 | 0.40, 0.61 | 208 m |
| 10–20 km | 0.86, 0.88 | 0.77, 0.93 | 0.74, 0.73 | 107 m |
| 20–50 km | 0.98, 0.92 | 0.87, 0.90 | 0.93, 0.81 | 98 m |

- For craters 3–10 km across, the rim keeps a larger fraction than the depth in every band poleward of 30°, and the 95% intervals of the difference exclude zero. At 10–20 km this holds only at 40–50°. Above 20 km there is no such excess.
- Rim class 3–4 craters 10–20 km across at 40–50° have 0.62 of the equatorial depth and 0.99 of the equatorial rim height.
- The missing depth is 80–210 m at 30–50°. Kreslavsky and Head (2002) describe the latitude-dependent mantle as meters thick, so one mantle layer is too thin. Carr and Head (2010) list concentric crater fill among the ice-related landforms at 30–55°, which is a better match. We read only the abstracts of both papers.
- This test does not separate fill from craters that formed shallow. Poleward of 50°, the rims are also lower (0.39–0.81 of the equatorial height).

## Fresh craters

- The 90th percentile depth of rim class 4 craters 8–100 km across is 0.306D^0.532 within 30° and 0.315D^0.517 at all latitudes (MOLA). The two differ by 1% at 20 km, so the fresh-depth relation changes little.
- Class 4 craters 3–8 km across are 23–25% shallower at 30–50° than within 30° (median depth over fresh depth, MOLA and MESA). Those fits therefore attribute some initial difference to degradation, and the 30–50° rate is an upper estimate.

## MESA

- MOLA and MESA give the same latitude trend for craters ≥3 km. MESA is leveled to MOLA, so this agreement is not fully independent.
- Only 19 craters 3–6 km have HiRISE depths, too few to measure the MESA error by band.
- **At 1–1.5 km, the MESA error changes with latitude.** MESA recovers 0.56 of the HiRISE depth within 30° (21 craters) and 0.76 at 30–50° (19 craters; p = 0.03). This error alone would make 30–50° craters look 35% deeper than equatorial ones.
- HiRISE depths at 1–1.5 km are lower at 30–50° (median d/D 0.079) than within 30° (0.128), but the difference is not significant (p = 0.09), and HiRISE targets are not a random sample. Rim scores at this size are also lower at 30–50° (0.34 against 0.49).

## Superposition graph

Crater depth is not an input to the edges. The topographic and rim-arc votes agree in 98%, 99.6%, and 98% of pairs in the three bands, and the rim-arc test calls the smaller crater younger in 88–89% of its votes in every band. The rim-arc test decides 61% of overlaps within 30° and 50% poleward of 50°.

## Prior work

Robbins and Hynek (2012, part 2) reported that smaller craters poleward of about 40° are shallower than equatorial ones, by up to a factor of 2–3, and that the pattern ends above 30 km. They attributed it to a weak, ice-rich near-surface layer. They also used a separate depth scale for high latitudes in the overall preservation class. This analysis uses the rim class, which is based on images.

Citekeys: `robbinsNewGlobalDatabase2012a`, `kreslavskyMarsNatureEvolution2002`, `carrGeologicHistoryMars2010`.

## Files and reruns

Scripts, in order: `depth_by_latitude.py`, `envelope_crosscut_by_latitude.py`, `score_by_latitude.py`, the fits (`scripts/sim_score_fit.py --lat LO,HI --area-n AREA`), `checks.py`, `fill_test.py`, `make_figure.py`. Noachian areas: 3.558×10⁷ (0–30°), 1.993×10⁷ (30–50°), and 1.278×10⁷ km² (>50°), from the unit at 10,000 equal-area cells scaled to the total of 6.828×10⁷ km².
