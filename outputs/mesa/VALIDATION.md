# MESA validation for crater depths

**MESA depths are trusted for craters ≥3 km.** At 3–5 km the median MESA depth is 0.90 of the HiRISE depth; at 2–3 km it is 0.76, and at 1–1.25 km it is 0.65. For craters ≥5 km, MESA depths are 1.02–1.13 times MOLA depths measured with the same method, and the log correlation is 0.987–0.999.

MESA v1 (Mitchell et al., 2026; `mitchellMESAMarsElevation2026`) is an 18 m DEM predicted from CTX images and leveled to MOLA. Mask values 0–2 are used (CTX-derived, network infill, short bridges); MOLA-guided fill is excluded.

## Method

`mcgraph/depth.py` measures every DEM the same way. The window is an azimuthal-equidistant grid with 80 cells per diameter.

- **Depth:** the median over 72 azimuths of the highest elevation at 0.8–1.25 r, minus the 5th percentile of elevation within 0.5 r.
- **Recentering:** a circle is fitted to rim-crest points with robust weights, from several starting positions. The shift is limited to 0.5 r, or 0.6 km for small craters (at most 1 r). If the fit fails, the catalog circle is kept.
- **Level:** 144 m for craters ≥5 km; 18 m for the HiRISE comparison.

Scripts: `scripts/mesa/{hirise_overlap,compare_hirise,compare_mola,measure_depths}.py`.

## 1. MESA against HiRISE DTMs (small craters)

Source: released DTMs on the public HiRISE site, craters with ≥75% of the rim inside the DTM, both DEMs measured on the same cells about the center fitted to the HiRISE rim (`hirise_depths.csv`; 143 craters with a depth from both).

| Diameter (km) | n | Median MESA/HiRISE | 16–84% |
| --- | --- | --- | --- |
| 1–1.25 | 38 | 0.65 | 0.35–0.89 |
| 1.25–1.5 | 24 | 0.68 | 0.35–0.81 |
| 1.5–2 | 22 | 0.71 | 0.38–0.91 |
| 2–3 | 30 | 0.76 | 0.45–0.89 |
| 3–5 | 24 | 0.90 | 0.70–1.01 |
| 5–5.5 | 5 | 0.95 | 0.85–0.98 |

- **The pilot's low d/D of small fresh craters comes from MESA.** Craters with degradation scores ≥0.8 have a median HiRISE d/D of 0.19 at 1–1.5 km and 0.19 at 1.5–2 km. MESA gives 0.07 and 0.06 for the same craters.
- **The bias has a large scatter below 3 km,** so one correction factor per size bin does not recover single depths.
- The MESA documentation reports the same effect: below 1 km wavelength, the predictions hold about 81% of the amplitude of CTX stereo DEMs.
- **Limits of this test.** The largest crater is 5.5 km. The 3–5 km bin has 24 craters. DTM sites are chosen for science targets, so they are not a random sample.

## 2. MESA against MOLA (43,016 craters, 5–150 km)

Median ratios, with the 16–84% range for MESA/MOLA (`mola_mesa_depths.parquet`):

| Diameter (km) | n | MESA/MOLA, same method | 16–84% | MOLA, this method / Robbins | MESA / Robbins |
| --- | --- | --- | --- | --- | --- |
| 5–10 | 20,002 | 1.125 | 1.050–1.279 | 1.004 | 1.139 |
| 10–20 | 12,536 | 1.062 | 1.021–1.138 | 1.049 | 1.121 |
| 20–50 | 8,403 | 1.034 | 1.011–1.081 | 1.080 | 1.122 |
| 50–150 | 1,881 | 1.021 | 1.008–1.054 | 1.130 | 1.157 |

| Rim class | n | MESA/MOLA, same method | MOLA, this method / Robbins | MESA / Robbins |
| --- | --- | --- | --- | --- |
| 1 (most degraded) | 16,568 | 1.050 | 1.049 | 1.114 |
| 2 | 11,131 | 1.063 | 1.048 | 1.125 |
| 3 | 10,546 | 1.104 | 1.033 | 1.139 |
| 4 (fresh) | 4,407 | 1.133 | 1.018 | 1.150 |

- **MESA/MOLA** is measured about the center fitted to MESA; the two Robbins columns use catalog centers.
- **The pilot's 11–17% is two effects.** At 5–10 km it is almost entirely the DEM (12.5%). At 50–150 km it is mostly the method (13.0%), and the DEM accounts for 2.1%.
- **Pixel size explains little of the DEM difference.** Averaging MESA over a 463 m disk lowers depths by 1.9% at 5–10 km and 0.8% at 10–20 km (the disk is smaller than a grid cell for most larger craters). The remaining 10.3% at 5–10 km is consistent with interpolation between MOLA tracks: it is smaller poleward of 60°, where tracks are dense. MESA/MOLA is 1.06 there and 1.13 equatorward of 60°.

## 3. Crater centers

- MESA rims sit a median of 0.19 km west and 0.17 km south of the catalog centers for craters 3–50 km. The offset keeps the same sign at all latitudes.
- The fit succeeds for 84% of craters ≥3 km: 99.8% of class 4 craters and 67% of class 1 craters (≥5 km). The other craters keep the catalog circle.
- Shifts for every crater ≥3 km are in `mesa_depths.parquet` (`shift_e_km`, `shift_n_km`, `fit_ok`).
- Recentering changes the median depth by less than 1% for craters ≥5 km.

## Consequences for the pipeline

- Rim-continuity tests and depths use craters ≥3 km.
- Depths at 3–5 km are about 10% low. The degradation fit tests a correction of that size.
