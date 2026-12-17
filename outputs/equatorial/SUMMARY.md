# Degradation fit within 30° of the equator

December 16, 2026. These results change no published output. All values are for craters on Noachian units with |latitude| < 30° (3.56×10⁷ km², 52% of the Noachian area). Higher latitudes are left out because small craters there have lost more depth than rim height, which indicates fill (`outputs/latitude/SUMMARY.md`).

## Results

1. **The late diffusivity (after 3.7 Ga) is 10–20 m²/Myr in all 12 fits that include the rim scores.** The clamped score calibration gives 3 (MOLA) and 10 m²/Myr (MESA). The fit to all latitudes gave 70–100 m²/Myr.
2. **After 3.7 Ga, a 10 km crater loses 5–13 nm/yr.** Golombek et al. (2006) found 1–10 nm/yr at Meridiani Planum, which lies near the equator.
3. **Before 3.7 Ga, the diffusivity is 0.6–2.5×10⁵ m²/Myr.** A 10 km crater loses 2.6–3.8 m/Myr and a 100 km crater 0.5–1.7 m/Myr.
4. **The younger crater is relatively deeper in 84% of 758 ordered pairs ≥10 km (95% interval 81–86%).** Early diffusion predicts 57–60%.
5. **Uniform early infill of 4–5 m/Myr predicts 70–72% and gives the same late rate.** It fits better than early diffusion for two of five depth sets and worse for three. In the fit to all latitudes it was worse by 36%.

## Late rate by depth set

| Depths | Fresh-depth relation | Diameter bins (km) | κ_late with scores | κ_late without scores |
| --- | --- | --- | --- | --- |
| MOLA | 0.28D^0.51 | ≥5 | 10 | 0.3 |
| MOLA | 0.28D^0.51 | 5–10, 10–20 | 10 | 0.3 |
| MOLA | 0.28D^0.51 | 5–10, 10–20, ≥20 | 10 | 0.3 |
| MOLA | 0.306D^0.532 | ≥5 | 15 | 15 |
| MOLA | 0.306D^0.532 | 5–10, 10–20 | 20 | 20 |
| MESA | 0.358D^0.515 | ≥5 | 15 | 15 |
| MESA | 0.358D^0.515 | 5–10, 10–20 | 20 | 30 |
| MESA | 0.358D^0.515 | 3–5, 5–10, 10–20, ≥20 | 20 | 50 |
| MESA | 0.358D^0.515 | 3–5, 5–10, 10–20 | 15 | 50 |
| MESA, corrected for smoothing | 0.358D^0.515 | 3–5, 5–10, 10–20 | 10 | 20 |
| MESA, corrected for smoothing | 0.358D^0.515 | 3–5, 5–10, 10–20, ≥20 | 15 | 30 |
| MESA, fresh median 0.80 | 0.358D^0.515 | 3–5, 5–10, 10–20, ≥20 | 15 | 30 |

The 0.306 and 0.358 relations are refit to the 991 class 4 craters 8–100 km across in this band.

## Early diffusion against early infill

| Depth set | Total deviance, diffusion | Total deviance, infill | Infill rate (m/Myr) | κ_late, infill | Younger deeper, infill |
| --- | --- | --- | --- | --- | --- |
| MOLA 0.28D^0.51, ≥5 km | 7,464 | 8,058 | 4 | 10 | 0.72 |
| MOLA 0.306D^0.532, ≥5 km | 7,240 | 8,443 | 4 | 15 | 0.70 |
| MESA, ≥5 km | 6,551 | 8,896 | 5 | 15 | 0.72 |
| MOLA 0.28D^0.51, 5–10 and 10–20 km | 11,411 | 7,282 | 4 | 10 | 0.72 |
| MESA, 3–5, 5–10, and 10–20 km | 24,317 | 12,485 | 4 | 15 | 0.70 |

Infill fits the size distribution worse in all five. These deviances come from one realization, as in the grid search. Those in the paper's Table 2 are means over three realizations and differ by less than 1%.

## Limits

- With the fresh-depth relation refit to class 4 craters, depths of craters ≥5 km fit equally well (within 2%) from 0.3 to 20 m²/Myr. The scores set the lower bound.
- The size trend of the scores at fixed relative depth is 0.68 per e-fold of diameter in this band and 1.02 at all latitudes. The late rate depends on extending that trend below 5 km.
- The model makes 1.8 times as many 1–2 km craters as the catalog contains, with or without the scores.
- The simulated rim-arc test changes the predicted fraction of younger, deeper craters from 57% to 56%, so the orientation test does not explain the crosscut mismatch (`orientation_selection.json`).
- No tested model reaches 84%. Infill that slows as a crater shallows has not been fit.

## Files

`equatorial_fits.sh` ran the fits, `equatorial_crosscut.py` the observed pairs (both in `scripts/latitude/`), and `orientation_selection_test.py --fit 63000,10,0.005 --lat 0,30 --area-n 3.558e7` (in `scripts/mesa/`) the orientation test. `scripts/paper2/equatorial_numbers.py` writes `numbers.json`, and `scripts/paper2/make_equatorial_figures.py` draws `figures/paper2/fig_*_equatorial.png`.
