# Part D: secondary craters

Numbers first; suggested text is at the end. Section and table numbers follow the plan file. I did not have the paper text, so check each suggestion against the current wording.

## Results

**Flags.** The Robbins and Hynek (2014) `SECONDARY` column flags 72,988 of the 385,049 catalog craters after matching.

- 383,944 craters share an ID. 199 of those IDs point to a different crater in the two releases; 100 craters were recovered by position, and 1,204 have no match (837 are 1–2 km, 93 are ≥10 km). Unmatched craters are treated as unflagged.
- Poleward of about 60° the two releases differ by 2–3 km in position at the same diameter, so a match on position alone fails there.
- The 2021 Mars Crater Database flags 55,300 matched craters. 46,047 are flagged by both, 26,941 only by Robbins and Hynek, and 9,253 only by the 2021 database.

| Flagged share | 1–2 km | 2–3 km | 3–5 km | 5–10 km | ≥10 km |
| --- | --- | --- | --- | --- | --- |
| Robbins and Hynek (2014) | 23.7% | 17.7% | 9.6% | 2.6% | 0.4% |
| 2021 database | 17.5% | 15.5% | 7.9% | 1.2% | 0.05% |

**Pair test (Table 3).** Flagged craters are not counted, but the area they excavated stays excluded. Brackets are 95% bootstrap intervals.

| Dmin | Ratio, all | Ratio, unflagged | Reversed, all | Reversed, unflagged |
| --- | --- | --- | --- | --- |
| 1 km | 1.66 [1.58, 1.73] | 1.46 [1.40, 1.52] | 12.4% [9.8, 15.0] | 7.9% [2.3, 11.8] |
| 1.5 km | 1.67 [1.57, 1.77] | 1.48 [1.41, 1.55] | 8.6% [4.7, 11.9] | 0.3% [0, 5.2] |
| 2 km | 1.72 [1.61, 1.82] | 1.56 [1.48, 1.71] | 4.9% [0.1, 9.8] | 0% [0, 7.3] |
| 3 km | 1.82 [1.71, 1.99] | 1.76 [1.64, 1.91] | 0% [0, 4.5] | 0% [0, 2.1] |

**Small vs large craters (16% vs 3%).**

| Counts | Ratio, 1–2 km | Scatter (σ of log ratio), 1–2 km | Reversed, 1–2 km | Reversed, ≥2 km |
| --- | --- | --- | --- | --- |
| All craters | 1.62 | 0.53 | 16% [11, 21] | 3% [0, 8] |
| Without Robbins and Hynek flags | 1.36 | 0.35 | 16% [7, 25] | 0% [0, 4] |
| Without 2021 flags | 1.40 | 0.36 | 20% [6, 30] | 0% [0, 2] |
| Without either | 1.33 | 0.33 | 16% [7, 25] | 0% [0, 4] |
| Random removal, same size mix (control) | 1.59 | 0.54 | 18% [12, 22] | 3% [0, 8] |

- Removing flagged secondaries does not remove the 1–2 km reversals. It lowers the scatter between interiors and the mean ratio together, and the two effects cancel in the reversal rate. The control changes neither.
- Flagged craters are 29% of the 1–2 km counts in older interiors and 15% in younger interiors (≥2 km: 13% and 5%). One possible reason is that the younger crater's own secondaries land in the older interior; I did not test this.

**Stacked ages (Table 4, Section 6.5).** At the ≥3 km cutoff, ages by class and by score change by about 0.01 Ga or less. At ≥1 km, class 1 goes from 3.54 to 3.48 Ga, class 2 from 3.44 to 3.38, class 3 from 2.54 to 2.36, and class 4 from 1.55 to 1.53.

**Near large fresh craters.** Reversal rates do not differ between pairs near class 4 craters and pairs far from them. For craters ≥20 km the 1–2 km rate is 5% [0, 45] within 10 radii (235 pairs), 23% [13, 40] at 10–20 radii (620), and 15% [9, 18] beyond 20 radii (2,980). Only 37 pairs lie within 5 radii, too few to fit. The radii are my choice: Rumil has no full text for `robbinsSecondaryCraterFields2011`, so I could not use its near-field distances.

**Clustering inside interiors.** Mean n_sigma of the 2nd-nearest-neighbor distance for 1–5 km craters (negative = clustered), comparing pairs reversed or ordered at p < 0.1, with the ordered group matched in crater count:

| Interior | Reversed | Ordered |
| --- | --- | --- |
| Younger, all craters | −0.61 [−0.90, −0.32] | 0.17 [−0.13, 0.49] |
| Younger, unflagged only | −0.27 [−0.55, 0.01] | 0.52 [0.10, 0.91] |
| Older, all craters | −0.59 [−0.82, −0.36] | −0.89 [−1.10, −0.68] |
| Older, unflagged only | −0.32 [−0.50, −0.13] | −0.39 [−0.60, −0.16] |

- Small craters are more clustered in the younger interiors of reversed pairs, with and without the flagged craters. This is consistent with secondaries that were not flagged.
- Groups are small (26–61 younger interior-bins, median 4 craters), and reversed pairs are selected for high younger counts, so treat this as supporting evidence only.
- The script uses great-circle distances on the spherical cap. Against craterstats on four interiors it gave −4.74 vs −3.72 (407 craters), −2.43 vs −2.64 (78), −0.89 vs −0.97 (19), and 0.57 vs 0.68 (3). The largest interior differs by 1.0; I have not traced why.

**Which pairs are reversed, and why (CTX check).** 77 pairs are reversed by their 1–2 km craters at p < 0.1 and not by larger craters; one more is also reversed by craters ≥2 km. 3,180 of 3,835 pairs can be tested.

- **Half or more of these reversals may be counting noise.** Noise alone would give 39 if every older interior were 1.62 times denser (the ratio with all craters), 58 at 1.36 times (without flagged secondaries), and 117 at equal densities. The 16% is a fitted population fraction that already allows for noise; a list of reversed pairs is not a list of resurfaced craters.
- **No measurement shows extra fill in the older craters.** Their MESA relative depth is 0.27, against 0.25 in 77 controls matched on edge type and approximately on size (p = 0.67), and the floor classes do not differ.
- **The younger craters differ more.** In reversed pairs they are more degraded (relative depth 0.25 against 0.57; rim and floor class p ≤ 0.0001) and smaller (median 24 against 44 km), and 29% of their 1–2 km craters are flagged secondaries, against 17% in controls (p = 0.008).
- **Images.** I viewed 80 pairs (40 reversed, 40 control) on CTX without the group labels and recorded calls before matching them:

| Call | Reversed | Control | Fisher p |
| --- | --- | --- | --- |
| Smooth, filled floor across most of the older crater | 22 of 40 | 12 of 40 | 0.04 |
| Same, older craters <200 km only | 20 of 36 | 10 of 23 | 0.43 |
| Chain or cluster of similar small craters in the younger crater | 7 of 40 | 0 of 40 | 0.01 |
| Same, younger craters <30 km only | 6 of 27 | 0 of 5 | not testable |

  The controls include more large basins and fewer small younger craters, so both differences are partly or wholly effects of size. Clusters are visible in some reversed pairs; neither fill nor clusters accounts for most of them.
- **Limits.** These are one pass by Claude at 0.01–0.7 km per pixel, not expert mapping. The groups were selected on the counts themselves. Files: `reversed_pairs.csv`, `reversed_ctx_calls.csv`, `reversed_chance.json`.

**Chain links (Section 6.3).** Of 15,686 rim-overlap edges, 2,542 join two craters <3 km, and 1,782 of those touch a flagged secondary.

- 241 of the 2,542 lie in linear groups (candidate chains): 321 of 629 groups of three or more are linear, against 209 expected by chance.
- Craters in these groups are flagged 87% of the time, against 23% for all craters <3 km.

| Edges removed | Edges | Depth ≥2 | Depth ≥3 | Depth 4 |
| --- | --- | --- | --- | --- |
| None | 0 | 6,960 | 269 | 3 |
| In linear groups | 241 | 6,925 | 261 | 1 |
| All overlaps of two craters <3 km | 2,542 | 6,643 | 220 | 0 |
| All edges touching a flagged secondary | 15,808 | 5,626 | 215 | 1 |

**Slopes (Section 5).** Both reproduce with craterstats `PowerLawMLE`: −1.083 ± 0.155 for craters with ≥100 relations (49 craters, unbounded fit, direct edges only) and −2.458 ± 0.045 for 3,416 catalog craters of 40–362 km (truncated fit). Other cutoffs from 50 to 200 relations give −1.11 to −1.21.

## One numerical issue in a published script

`scripts/age_pair_test.py` does not renormalize its normal weights on the grid, so a fit with a width below the grid step (0.05 or 0.08) gets an inflated likelihood. It does not change the published values: the corrected version here reproduces every point estimate. It did produce zero-width fits once secondaries were removed, so this summary uses the corrected version. I have not edited the published script.

## Suggested text

**Section 5.** "The number of relations per crater follows a power law with a cumulative slope of −1.08 ± 0.15 for the 49 craters with at least 100 relations. The slope for catalog craters of 40–362 km is −2.46 ± 0.05 (maximum-likelihood fits; Robbins et al., 2018)."

**Section 6.3.** "Rim overlaps between two craters smaller than 3 km account for 2,542 of the 15,686 rim-overlap edges, and 1,782 of them involve a crater classified as a secondary by Robbins and Hynek (2014). Without these 2,542 edges, the number of craters at chain depth 2 or more decreases from 6,960 to 6,643, and the number at depth 3 or more decreases from 269 to 220."

**Section 6.5.** "Excluding the 72,988 craters classified as secondaries by Robbins and Hynek (2014) changes the stacked ages from craters ≥3 km by about 0.01 Ga or less. For craters ≥1 km the stacked age of class 3 interiors decreases from 2.54 to 2.36 Ga."

**Section 9.** "Classified secondaries do not account for the reversals at 1–2 km: the fraction of reversed pairs is 16% with them (95% interval 11–21%) and 16% without them (7–25%). Their removal lowers the older-to-younger density ratio at 1–2 km from 1.62 to 1.36. The classification is conservative (Robbins and Hynek, 2014), and 1–5 km craters are more clustered in the younger interiors of reversed pairs, which is consistent with secondaries that remain unclassified."

Citation keys: `robbinsSecondaryCraterPopulation2014`, `robbinsRevisedRecommendedMethods2018`, `michaelPlanetarySurfaceDating2012`. The 2021 database paper (Lagain et al., GSA Special Paper 550) needs to be added to Rumil before it is cited.

## Files

`secondary_flags.csv.gz` (one row per crater), `match_summary.json`, `flag_comparison.json`, `pair_test_by_flag.json`, `degradation_stacked_ages.csv`, `score_stacked_ages.csv`, `near_large_fresh_{all,noflag}.json`, `interior_randomness_{all,noflag}.json`, `chain_links.json`, `powerlaw_slopes.json`. Scripts are in `scripts/secondaries/`.
