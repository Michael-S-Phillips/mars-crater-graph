# Part C: MESA in the pipeline

Numbers first; suggested text is at the end. I did not have the paper text, so check each suggestion against the current wording. Validation of the depths is in `VALIDATION.md`; every analysis here uses craters ≥3 km.

## Results

- **The graph barely changes.** 13 edges are added and 12 dropped out of 77,661, and none reverse.
- **MESA does not orient many of the undecided overlaps.** 124 of the 10,510 get a vote, all from topography alone, so none enter the default graph.
- **κ_late stays at 70–100 m²/Myr** in all 12 fits that include the degradation scores. The earlier ≤10 m²/Myr from MOLA depths alone depends on the fresh-depth envelope, and neither MOLA nor MESA supports it once the envelope is refit.
- **Fresh craters are deeper than the model assumes.** The 90th-percentile envelope is 0.354 D^0.518 on MESA, 27–30% above 0.28 D^0.51 for craters ≥5 km.
- **The crosscut result holds to 3 km at a lower rate:** the younger crater is relatively deeper in 75% of 5,060 Noachian pairs ≥3 km and 79% of 2,190 pairs ≥10 km (83% before). The best-tested measurement gives 80%, or about 77% after correcting its known bias (Section 5).

## 1. Rim-continuity test and graph

MESA rims sit about 0.2 km southwest of the catalog centers, so I ran the test with three choices of center (`compare_graph.json`, `figures/mesa/fig_mesa_rim_test.png`):

| Smaller crater ≥3 km | Overlaps decided | Agree with rim-arc test | Agree with degradation class |
| --- | --- | --- | --- |
| MOLA (published) | 1,517 | 98.1% of 1,021 | 88.7% of 878 |
| MESA, catalog centers | 1,740 | 98.8% of 1,225 | 90.1% of 1,004 |
| MESA, each crater recentered | 1,179 | 97.6% of 753 | 86.2% of 623 |
| **MESA, catalog centers + constant offset (used)** | 1,745 | 98.6% of 1,238 | 89.7% of 1,009 |

- The offset is the median rim shift of class 3–4 craters 3–20 km across (0.21 km west, 0.17 km south). I chose it because it corrects a measured registration difference and works at all sizes. I had seen the agreement of the first two MESA versions before adding it, so this was not a blind choice. At ≥3 km its scores are within 0.4 points of plain catalog centers.
- Below 3 km, agreement with the rim-arc test is 84% (1–2 km) and 91% (2–3 km). Those votes are not used.

**Table 2 with MESA** (implied accuracy uses the 89.8% ceiling from containment pairs):

| Method | Edges, MOLA → MESA | Degradation agreement, MOLA → MESA | Implied accuracy, MOLA → MESA |
| --- | --- | --- | --- |
| Rim arc only | 14,684 → 14,467 | 90.0% → 90.0% | 1.00 → 1.00 |
| Rim arc + topography | 1,002 → 1,220 | 95.4% → 94.3% | 1.00 → 1.00 |
| Topography only | 496 → 507 | 73.4% → 73.8% | 0.79 → 0.80 |

- 308 rim-arc edges gain support from topography and 91 lose it, so high-confidence edges increase by 22%.
- Topography alone stays weakest at 3–5 km: 11 of 22 agree with the degradation classes.
- The 137 overlaps that gain an orientation (124 low, 12 medium, 1 high confidence) agree with the degradation classes in 74% of 43 cases [60, 85]. 125 overlaps lose theirs.
- **CTX blind check:** 38 of 40 default-graph pairs are correct, the same as before. MESA topography votes agree with 7 of 8 judged pairs; MOLA votes agreed with 8 of 8.

## 2. Depths and the degradation fit

Depths were measured for 79,824 craters ≥3 km (`mesa_depths.parquet`). The fit used 12 combinations of depth source, envelope, and diameter bins (`sim_score_fit_*.json`, `figures/mesa/fig_mesa_kappa.png`). κ_late was searched from 0.3 to 200 m²/Myr, so a best value of 200 is a lower bound.

| Depths | Envelope | Diameters (km) | κ_late, with scores | κ_late, depths and density only |
| --- | --- | --- | --- | --- |
| MOLA | published | ≥5, one bin | 70 | 0.3 |
| MOLA | published | 5–10, 10–20 | 70 | 0.3 |
| MOLA | refit to MOLA | ≥5, one bin | 100 | ≥200 |
| MOLA | refit to MOLA | 5–10, 10–20 | 100 | 20 (flat) |
| MESA | refit to MESA | ≥5, one bin | 70 | ≥200 |
| MESA | refit to MESA | 5–10, 10–20 | 70 | 30 (flat) |
| MESA | refit to MESA | 3–5, 5–10, 10–20 | 70 | ≥200 |
| MESA, corrected for smoothing | refit to MESA | 3–5, 5–10, 10–20 | 70 | 100 |

"Flat" means that κ_late from 0.3 to 70 changes the misfit by less than 3%.

- **MESA depths are consistent with 70 m²/Myr and do not support ≤10.** The evidence against ≤10 comes from craters 3–5 km: their misfit is lowest at 50–100 m²/Myr, with or without the 10% depth correction.
- **For craters ≥5 km, depths alone do not determine κ_late.** The best value moves from 0.3 to ≥200 when only the envelope or the binning changes. The published ≤10 is one of these outcomes, and the same MOLA depths in one bin give ≥200 with their own envelope.
- **The scores set the value.** MESA depths do not narrow the 20–200 range.
- **The model does not fit the depth distributions in detail.** Misfits are thousands of deviance units for 25,000–58,000 craters, and the ≥20 km bin fits worst (too few shallow craters in the model). The other four variants include that bin or a different fresh median; they give 70–100 with scores. Formal uncertainties from the deviance would be too small, so none are quoted.

## 3. Fresh-depth envelope

From 1,412 class 4 craters, 8–100 km (`fresh_envelope.json`), depth in km:

| | Median | 90th percentile |
| --- | --- | --- |
| MOLA (Robbins depths) | 0.232 D^0.548 | 0.315 D^0.518 |
| MESA | 0.264 D^0.547 | 0.354 D^0.518 (A 0.337–0.397, B 0.479–0.536) |
| In the model now | | 0.28 D^0.51 |

- The exponent does not need to change. The coefficient does: MOLA's own 90th percentile is about 14% above the model envelope at 8–100 km, and MESA's is about 29% above it.
- About a quarter of the increase from Robbins' MOLA depths to MESA is the measuring method: on these 1,412 craters, my method gives a 90th percentile 3% above Robbins' on the same MOLA data, and MESA adds 9%.
- 3–4 km class 4 craters have a 90th-percentile d/D of 0.18 on MESA and 0.15 on MOLA. MESA is about 10% low at this size, so the 0.2 D limit for small craters is still reasonable.

## 4. Crosscut test

Share of Noachian rim-overlap pairs in which the younger crater is relatively deeper (`crosscut_mesa.json`):

| Both craters | All pairs | Rim-arc edges only | Both d/D < 0.05 |
| --- | --- | --- | --- |
| ≥3 km | 75% of 5,060 [73, 76] | 72% of 4,177 | 61% of 2,205 |
| ≥5 km | 77% of 3,639 [76, 79] | 75% of 2,818 | 66% of 1,829 |
| ≥10 km | 79% of 2,190 [78, 81] | 77% of 1,546 | 72% of 1,343 |
| ≥10 km, published | 83% of 1,991 | 80% | 77% |

- Rim-arc edges are the independent test, because topography edges use the same elevations as the depths.
- **The drop from 83% to 79% comes from the measuring method, not from MESA.** On the same 1,928 pairs ≥10 km, Robbins' MOLA depths give 82.8%, my method on MOLA gives 78.6%, and my method on MESA gives 79.7% (`crosscut_by_depth_source.json`). Section 5 tests which is closer to the truth.
- The rate is the same in pairs where the younger crater leaves most of the older floor intact (79% of 1,395 pairs ≥10 km).
- The degradation model gives 57–59% at its best fits, so it still underpredicts this fraction.

## 5. Which depth method is closer to the truth

**About 80% for pairs ≥10 km, and about 77% after a bias correction. The 83% is probably 3 points or more too high.** Rim-arc edges alone give 76%, or about 73% corrected.

The two original methods use similar definitions. Robbins and Hynek (2012) traced the rim and the lowest parts of the floor by hand on MOLA and took the difference of the means. Mine takes the median rim crest minus the 5th percentile of the inner floor. Four tests (`depth_method.json`):

1. **Known truth.** I stamped an idealized younger crater onto 4,000 isolated real craters, using the geometry of real pairs, and measured both craters.

| Measurement (MOLA, both ≥10 km) | True share | Measured share | Error |
| --- | --- | --- | --- |
| Original: 5th-percentile floor | 66.1% | 75.5% | +9 points |
| Median floor | 69.2% | 75.6% | +6 points |
| Median floor, partner masked | 69.2% | 72.0% | +3 points |

   Overlap makes the younger crater look too deep, because part of its rim sits on the older crater's rim or wall. "Masked" leaves out the smaller crater when the larger is measured, and the larger crater's rim when the smaller is measured. The rule uses size only, never the known order.

2. **Real pairs.** On the same 1,388 pairs ≥10 km:

| Depths | All pairs | Rim-arc edges only (954) |
| --- | --- | --- |
| Robbins | 83.1% | 80.4% |
| Original method, MOLA | 81.0% | 78.3% |
| Median floor, masked, MOLA | 80.0% [78, 82] | 76.1% |
| Median floor, masked, MESA | 80.3% [78, 82] | 76.0% |

   - Robbins is 3.1 points above the masked method [1.3, 4.8]. The two disagree on the order for 165 pairs.
   - Masking lowers the median-floor rate by 5.0 points here and by about 4 points in the synthetic test, so the test captures this effect.
   - The original method comes close to the masked rate only because its errors partly cancel.

3. **Robbins depths by role.** Relative to the masked method, Robbins' depths of older craters are 2–5% shallower than his depths of isolated craters of the same class. His depths of younger craters show no such difference. This raises the rate. It would be expected if his rim trace includes the part of the older rim that the younger crater lowered, but I did not check his traces.

4. **HiRISE and degradation scores.** At 3–5.5 km, Robbins' depths (25 craters) and my method on MOLA (29) are both a median of 0.72 of the HiRISE depth, so MOLA's resolution limits both. MESA is 0.90. These tests do not separate the methods.

**Limits.** Robbins' hand tracing cannot be run on the synthetic craters, so test 1 covers only the automated versions. The size of the bias depends on the assumed mix of depths and on an idealized crater shape, so the 3-point correction is approximate. Masking removes about 30% of pairs; Robbins' rate is the same with them (83.3%) and without them (83.1%). The masked method was chosen after seeing the results of test 1.

**What would settle it:** blind tracing of rims and floors by a person for the 165 pairs on which the two methods disagree.

## Suggested text

**Section 3.4 (rim continuity and depths).** "We repeated the rim-continuity test on MESA (Mitchell et al., 2026), an 18 m DEM predicted from CTX images and leveled to MOLA, after shifting the catalog centers by the median offset of 0.21 km west and 0.17 km south. For smaller craters ≥3 km, the MESA votes agree with the rim-arc test for 98.6% of 1,238 pairs, compared with 98.1% of 1,021 pairs on MOLA. The default graph changes by 25 of 77,661 edges, and no edge reverses. MESA depths are a median of 0.90 of HiRISE depths at 3–5 km and 0.65 at 1–1.25 km, so we use them only for craters ≥3 km."

**Section 4 (Table 2).** Keep the published table and add: "With MESA in place of MOLA, implied accuracy is 1.00 for rim-arc edges, 1.00 for edges supported by both tests, and 0.80 for topography alone. MESA orients 124 of the 10,510 undecided overlaps, all from topography alone, and these are excluded from the default graph."

**Degradation model.** "Depths of craters ≥5 km do not constrain κ_late. With the fresh-depth envelope of 0.28 D^0.51, MOLA depths prefer values ≤10 m²/Myr; with an envelope refit to class 4 craters, the same depths prefer higher values. MESA depths of 3–5 km craters are best fit at 50–100 m²/Myr. All 12 fits that include the degradation scores give 70–100 m²/Myr, within the range of 20–200 m²/Myr across the earlier variants."

**Crosscut test.** "For 1,388 Noachian pairs ≥10 km, the younger crater is relatively deeper in 80% (95% interval 78–82%) when each crater is measured with its overlapping partner masked, on both MOLA and MESA, and in 83% with the depths of Robbins and Hynek (2012). For pairs ordered by the rim-arc test alone, the rates are 76% and 80%. Synthetic overlaps show that the masked measurement overestimates the rate by about 3 percentage points."

**Abstract.** No result reverses. Change it only if it quotes the 83% (use "about 80% for craters ≥10 km") or ≤10 m²/Myr (remove). One optional sentence: "Repeating the topographic test on an 18 m global DEM changes 25 of 77,661 edges."

Citation keys: `mitchellMESAMarsElevation2026`, `robbinsNewGlobalDatabase2012`.

## Not done

- I did not change the envelope used by the published fits, and no published output was overwritten.
- MESA depths at 3–5 km rest on 24 HiRISE craters. CTX stereo DEMs would give a larger check.

## Files

- **Graph and validation:** `edges.csv`, `nodes.csv.gz`, `pairs_evidence.parquet`, `unresolved_overlaps.csv`, `mars_crater_strat_graph.graphml.gz`, `summary.json`, `validation.json`, `compare_graph.json`
- **Depths:** `mesa_depths.parquet`, `mola_mesa_depths.parquet`, `hirise_depths.csv`, `fresh_envelope.json`
- **Fits and crosscut:** `sim_score_fit_*.json`, `crosscut_mesa.json`, `crosscut_mesa_3_10km.json`, `crosscut_mesa_graph.json`, `crosscut_by_depth_source.json`
- **Depth-method tests:** `depth_method.json`, `depth_method_pairs.parquet`, `depth_method_synthetic.parquet`, `depth_method_hirise.csv`
- **Scripts:** `scripts/mesa/`

## Rerunning the degradation fits

Simulations: `sim_cratering.py --side 8263 --tau-max 0.04 --arc-frac 0.3 --seed 1` (and seeds 2 and 3). They reproduce the published best fit exactly. The eight fits in the table then use

```
sim_score_fit.py --calib trend --ke 50000,63000,79191,99661.8,125424 --kl 0.3,3,10,20,30,50,70,100,150,200 --ei 0,0.005,0.01,0.02
```

with these additions: `--depths outputs/mesa/mesa_depths.parquet --d0c 0.354,0.518` (MESA), `--d0c 0.315,0.518` (MOLA, refit envelope), `--depth-bins 5,362` / `5,10,20` / `3,5,10,20` (bins), and `--depth-scale 0.90,0.95,1` (smoothing correction).
