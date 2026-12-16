# An age surface for Mars from crater counts and superposition order

Prototype, December 16, 2026. This analysis is separate from the published results and changes none of them. Citekeys refer to the Rumil library.

## Results

- **A continuous map is feasible.** The model assigns a crater-retention age and a 68% interval to every point on Mars at ~120 km resolution, and it draws the floors of 24,317 craters 10–200 km across at their own ages (`figures/age_surface/fig_age_surface.png`).
- **The surface predicts craters it has not seen better than the geologic map does.** Fit to a random half of the craters, it gains 0.36 bits per held-out crater over a single global age. One age per Tanaka et al. (2014) unit gains 0.31 bits (two random splits).
- **The superposition graph does not improve the terrain ages.** Adding order relations changes the terrain score by −0.002 bits per crater. Crater counts already contain nearly all of the terrain-age information.
- **The graph may improve the ages of crater floors that have an older neighbor.** For these floors, the gain over dating each crater from its own count is 0.13 bits per held-out crater with crater order and 0.01 without it. The sample is small: 103–110 held-out craters per split, and a total gain with order of 14 ± 6 bits in each split.
- **The map dates crater retention.** Craters ≥3 km give 0.67 of the crater time that craters ≥10 km give on middle Noachian highlands, so ages there are minimum ages for the crust.

![Age surface](../../figures/age_surface/fig_age_surface.png)

## Approach options

| Option | What it does | Assessment |
| --- | --- | --- |
| 1. Interpolate the existing crater ages | Kriging between the 24,382 dated craters | Biased young. Craters form throughout the life of a surface, so their mean crater time is 0.48 of the terrain's (0.49 in simulations). |
| 2. Smooth the crater density | Counts in moving windows or a smooth field | Sound for terrain. It gives no crater-floor ages and ignores order. |
| 3. One age per mapped unit | Counts pooled by geologic unit | Simple, but each unit becomes one age everywhere. Scores 0.31 bits. |
| 4. Spread ages along graph edges | Older and younger bounds passed from dated craters | Reaches only connected craters. The graph has 14,415 separate clusters. |
| **5. Terrain as the oldest node (prototype)** | Options 2 and 4 in one model | Chosen. Every cluster connects to the terrain beneath it, so one model covers the planet. |

## How the prototype works

Every crater is younger than the surface it landed on. We therefore add the terrain to the graph as the oldest member of every cluster, which ties the 67,140 separate pieces (craters ≥3 km, most of them single craters) to one smooth surface.

1. **Ages as crater time.** Ages are expressed as the number of craters ≥1 km formed per km². Impacts arrive at a constant rate in this unit, so counting and ordering can be combined before choosing a chronology.
2. **Upward pass.** Starting from the youngest craters, the model computes how probable each crater's count and superposed craters are for every possible age, then passes that result to the crater or terrain beneath it.
3. **Smooth terrain.** Terrain ages vary smoothly between 10,000 cells. The data set the smoothing (about 2,000 km correlation range, a factor of 2.7 in crater time at one standard deviation).
4. **Downward pass.** Each of 120 draws assigns an age to the terrain and then to every crater, with each crater younger than everything beneath it. No order relation is violated in any draw.

Crater times convert to years with the Hartmann and Neukum (2001) chronology. The 13,083 order links include 1,791 that are presumed: the smaller crater's center lies inside the larger crater, but the graph has no recorded order.

## Checks

**Synthetic planets.** On two simulated planets with known ages and erasure by later craters, terrain ages are unbiased (<0.4%). The 68% intervals contain the true terrain age 74–75% of the time and the true crater age 66–67% of the time. Within ~200 km of a sharp age boundary, the 68% intervals contain the truth only 35–39% of the time.

**Mapped epochs.** Model age and mapped epoch have a rank correlation of 0.81 over 7,177 cells. The model epoch matches the mapped epoch in 47% of cells and falls within one epoch in 88%. The geologic map also used crater densities, so this check is only partly independent.

**Rim degradation.** Crater ages from this model correlate with `DEG_RIM`, which the model does not use, at −0.26. The published sequence-model ages correlate at −0.10. Part of the increase comes from the terrain age that each crater now inherits. The new crater intervals are also wider (a median factor of 5.2 in crater time, compared with 3.4).

![Tests](../../figures/age_surface/fig_age_surface_tests.png)

## Regional values

| Region | Model age, Ga (68% interval) |
| --- | --- |
| Arabia Terra | 3.88 (3.86–3.91) |
| Noachis Terra | 3.85 (3.82–3.88) |
| Argyre floor | 3.69 (3.65–3.74) |
| Hellas floor | 3.62 (3.56–3.66) |
| Isidis floor | 3.55 (3.49–3.61) |
| Elysium rise | 3.54 (3.46–3.60) |
| Tharsis rise | 1.68 (1.29–2.30) |

Values are medians over the cells in a latitude–longitude box. The intervals are typical of single cells, and they exclude the chronology error.

## Draft crater catalog and first independent test

`crater_catalog_linked.csv.gz` lists all 83,370 linked craters and gives a model age range for 83,346. The other 24 are possible basin rings or duplicates. **It is a draft and is not in this repository.**

- **Most entries are upper limits.** Counts and order narrow the range by at least a third for 45% of linked craters 20–200 km across and for 6% of smaller ones. For quality C, quote `T95` ("younger than") and not the median.
- **Quality flags.** A: range narrowed by at least a half relative to the terrain age alone. B: by at least a third. B200: craters ≥200 km, dated from their own floor counts, with order not enforced. C: terrain limit only. X: no age.
- **The model makes too many young craters.** Lagain et al. (2022) list 49 craters ≥20 km younger than 600 Ma on Noachian and Hesperian units within 35° of the equator. This model expects 154 there (68% interval 142–166); a constant flux predicts 101. Their list may be incomplete. The likely cause here is the loss of craters 3–20 km from old terrain, which the model does not include.
- **Rim class carries age information the model does not use.** Of the 49 young craters, 46 are class 3 or 4.

Scripts: `crater_catalog.py`, `compare_lagain.py`, `make_paper_figure.py`.

## Resurfacing map: two ages per place

Craters ≥8 km and craters 2–5 km are fitted as separate fields on terrain outside larger craters. Craters flagged as secondaries in either published list are removed from the 2–5 km count. The small-crater density is divided by 0.81, the deficit measured on plains units (AHv, lHv, lHl), which assumes those plains have lost no craters.

| Epoch | Age, ≥8 km (Ga) | Age, 2–5 km (Ga) | 2–5 km craters present / expected |
| --- | --- | --- | --- |
| Early Noachian | 3.94 | 3.74 | 0.31 |
| Middle Noachian | 3.92 | 3.74 | 0.35 |
| Late Noachian | 3.88 | 3.72 | 0.43 |
| Early Hesperian | 3.72 | 3.67 | 0.73 |
| Late Hesperian | 3.55 | 3.54 | 0.97 |

- Values are medians of ~120 km cells equatorward of 75°. More than half of the expected 2–5 km craters are missing on 48% of that area, and on 21% with ≥95% probability.
- The small-crater age varies by 0.06 Ga across Noachian terrain (one standard deviation); counting error accounts for 0.03 Ga.
- The age rises with crater size (3.69 Ga at 1–1.5 km, 3.83 Ga at 5–8 km, middle Noachian), consistent with gradual loss. It is a retention age, not the date of one event.
- Plains units depart from the pooled correction: the median ratio is 1.51 on lHv, 1.14 on AHv, and 0.96 on lHl.
- Against the 48 type areas of Platz et al. (2013), ages from craters ≥8 km have a median offset of +0.01 Ga, a median absolute difference of 0.10 Ga, and a rank correlation of 0.73. The 68% intervals overlap at 56% of sites.

Scripts, in order: `resurfacing_bands.py`, `resurfacing_map.py`, `resurfacing_check.py`, `compare_platz.py`, `make_resurfacing_figure.py`. Figure: `figures/age_surface/fig_resurfacing.png`.

## Can well-dated craters tighten the ages of the craters linked to them?

Order already passes age information between linked craters in the model. `anchors.py` compares the 68% range from each crater's own counts with the range after order is added (craters ≥3 km; 27,233 linked).

| Craters linked to one dated to within a factor of 3 in crater time | Number | Width from counts (Ga) | Width with order (Ga) |
| --- | --- | --- | --- |
| Older neighbors | 162 | 0.43 | 0.12 |
| Younger neighbors | 10,273 | 0.40 | 0.80 |

- A dated crater gives its older neighbors a minimum age, which narrows them because the terrain already sets a maximum. It gives its younger neighbors only a maximum age.
- The well-dated craters are large (median diameter 36 km), and large craters are usually the older member of a pair. Only 1,105 linked craters (4%) have both an older and a younger neighbor.
- Including the craters ≥200 km as dated members changes the share of craters narrowed by at least one third by 0.5 percentage points or less in every size range.
- If all 8,976 linked craters ≥20 km were dated to 10% in crater time, the median width for their 11,274 smaller neighbors would fall from 0.86 to 0.65 Ga, and 2% of them would narrow by at least one third. In this simulated test the 68% ranges contain the true value 67% of the time.

## Crater ages against Robbins et al. (2013)

Their online Table 3 lists ages for 73 craters ≥150 km, all of which match linked craters. With the same chronology (Ivanov, 2001), our ages are a median of 0.19 Ga younger than their isochron ages, the rank correlation is 0.56, and our 95% range contains their age for 14% of craters. They counted craters on rims; we count on floors. Raising the smallest counted crater from 3 to 15 km reduces the offset from 0.20 to 0.13 Ga, so lost small craters account for about one third of it. Later filling of the floors could explain the rest, but we have not tested that.

## Crater loss: the corrected model

The first version assumed that every crater ≥3 km that formed is still visible. `crater_loss.py` fits the chance that a crater survives as an exponential in crater time, by size, from 992 groups of terrain cells (≥16 km taken as complete). `age_surface_loss.tif`, `cells_loss.csv.gz`, and the crater catalog now use this model. The `_d3` files and the sections above describe the first version.

| Formed at | 3–5 km still present | 5–8 km | 8–16 km |
| --- | --- | --- | --- |
| 3.5 Ga | 0.75 | 0.84 | 0.93 |
| 3.8 Ga | 0.34 | 0.52 | 0.76 |
| 3.9 Ga | 0.14 | 0.30 | 0.61 |

These values use one loss rate for the whole planet.

| Test | First version | With loss | With loss, other time scale |
| --- | --- | --- | --- |
| Robbins et al. (2013), 40 craters 150–200 km: median offset (Ga) | −0.17 | −0.09 | −0.13 |
| Share of their ages inside our 95% range | 15% | 58% | 33% |
| Craters ≥20 km younger than 600 Ma (49 measured; 101 for a constant flux) | 153 | 102 | 127 |
| Platz et al. (2013), 48 sites: median offset (Ga) | −0.02 | +0.04 | −0.02 |

- **Time scale.** The size bands disagree with the production function by up to 1.7 times, and counts alone cannot say which band is right. The main version spreads the disagreement over all bands. The other version treats craters ≥16 km as exact. The choice changes the median terrain age by 0.04 Ga and should be reported as a systematic error. The "other" column was run with one loss rate for the planet.
- **Young craters.** The corrected model equals the constant-flux expectation for our production function. The Lagain et al. (2022) list cannot test it (next section).
- **Synthetic planets (2).** With loss built in and refitted, terrain bias falls from −0.15 to −0.19 in log time to +0.01 to +0.04. The 68% ranges contain the true value for 74% of terrain and 68–70% of craters. Without the correction: 32–39% and 48–53%.
- **Terrain ages** rise by a median of 0.05 Ga: middle Noachian 3.86 to 3.97, late Hesperian 3.57 to 3.59 Ga.

### The list of young craters is selected

Lagain et al. (2022, Section 2.3.1) started from 6,554 craters ≥20 km, kept those with an ejecta blanket and preservation state ≥2, and removed by eye those with disturbed ejecta. That left 521, of which 49 are younger than 600 Ma. `lagain_selection.py` applies the rules we can reproduce (`DEG_RIM` ≥2 and `DEG_EJC` ≥2).

| Expected craters ≥20 km younger than 600 Ma | Number |
| --- | --- |
| Model, whole region | 102 |
| Model, craters that pass the first two rules (1,914 of 6,447) | 88–93 |
| Constant flux, Ivanov (2001) production function | 101 |
| Constant flux, Hartmann (2005) production function, which their ages use | 70 |
| Published list | 49 |

The removal by eye excludes a further 73% of the craters that pass and cannot be reproduced. It could account for the rest of the difference, so the comparison does not show an error in our ages. The authors consider the 49 complete because their sizes fit a 600 Ma isochron. With the same production function we estimate 18 craters ≥40 km; the list has 6.

Their data repository (Zenodo 5768723, versions 1 and 2) holds only the 49 craters. The other 472 ages were not found in their other Zenodo records or by web search; the journal page was not checked.

The rim-class calibration assumed that unlisted craters are older than 600 Ma. Dropping that assumption and correcting for the selection changes the class probabilities at 300 Ma by ≤0.04. The catalog still uses the first calibration.

### Held-out craters with crater loss

The terrain score is unchanged (0.36 bits per crater against 0.31 for one age per geologic unit). For floors with an older neighbor, order gives 0.06–0.09 bits per crater (1.5–2.1 standard errors) and terrain age alone gives −0.13 to −0.07 (`holdout_loss.json`). The first version gave 0.13 with order.

### Latitude

Depth/diameter depends on latitude (`outputs/latitude/SUMMARY.md`). MESA depths of 3–5 km craters on Noachian units show it: median 0.096–0.100 within 30°, 0.071 at 30–40°, 0.038 at 40–50°, and 0.024 at 50–60° (`latitude_check.json`). MESA is too shallow to test 1–1.5 km craters. Loss times are 0.75–0.80 of the equatorial value at 30–50° and 0.66–0.91 at >50°, so the model uses three latitude zones. The published-age tests change by ≤0.01 Ga. On the resurfacing map, middle Noachian highlands retain 0.31–0.37 of the expected 2–5 km craters in every latitude band from 0° to 75°.

### Rim degradation as an age indicator

`rim_class_calibration.py` calibrates the rim class (1–4) on the 48 ejecta-dated craters of Lagain et al. (2022) that lie on Noachian or Hesperian units, plus 6,399 older craters in the same region. Nothing from paper 2 is used. With the calibration taken from the other half of the region:

- The median 68% width for linked 20–50 km craters falls from 0.31 to 0.25 Ga. For 50–200 km craters it does not change by more than 0.005 Ga.
- The model's chance that a crater is younger than 600 Ma rises from 0.04 to 0.13 for the dated young craters and stays at 0.015 for the others.
- It is calibrated for craters ≥20 km within 35° of the equator, and the catalog uses it only there (5,604 craters). Rim class changes with latitude, and no ejecta ages exist for smaller craters in this set.

### Catalog after the correction

83,346 craters are dated. Counts, order, and rim class narrow the range by at least one third for 33% of linked craters 20–200 km and 5% of smaller ones (first version: 45% and 6%). The share is lower because lost craters weaken floor counts. The median offset from all 73 ages of Robbins et al. (2013) is −0.11 Ga (first version: −0.19).

## Limits

- **Chronology.** The intervals cover counting and interpolation only. The Ivanov (2001) chronology gives ages 0.03 Ga older on surfaces >3.5 Ga and a median 0.24 Ga older on surfaces <3.3 Ga.
- **Lost small craters.** The ≥1 km version of the map gives 0.19 of the ≥10 km crater time on middle Noachian highlands and 0.89 on late Hesperian volcanic plains. Erosion and burial remove small craters, so a map from small craters dates the last resurfacing.
- **Thin cover.** Middle Amazonian units give 3.58 Ga, because large craters beneath thin deposits remain visible. The map dates the buried surface there.
- **Sharp contacts.** Smoothing blurs real boundaries such as lava-flow margins. Loosening the smoothing across mapped contacts (to 0.3 of its strength) raises the model evidence by about 100 log units and the held-out score by 0.002 bits. We left contacts out to keep the geologic map as a check.
- **Sparse areas.** The 68% interval exceeds 0.5 Ga on 7% of the surface, mainly Tharsis and the poles. The polar caps receive ages of 1.2–1.3 Ga, which reflect smoothing from surrounding terrain and should not be used.
- **Single-age floors.** Each crater 10–200 km across receives one age for its whole floor. Later infill is not modeled. Ejecta blankets receive the terrain age.
- **Approximation.** 467 craters have more than one older neighbor. Their ages satisfy every relation, but they inform only one older neighbor in the upward pass.
- **Secondary craters** are included. The secondary-crater tests found shifts ≤0.01 Ga in the Table 4 ages at ≥3 km; we did not repeat that test on this map.

## Next steps, in order of value

1. Settle the time scale with surfaces dated independently, and find ejecta ages for craters <20 km so that degradation can be calibrated there.
2. Add mapped contacts as places where age can jump, then test against units dated independently.
3. Include the chronology error in the intervals.

## Prior work

Our searches on December 16, 2026 found no released global age surface for Mars and no catalog of individual ages for all Martian craters. The search is not exhaustive. The nearest work we found:

- **Mapped units on Mars.** Tanaka et al. (2014) give crater densities and epochs for each mapped unit outcrop, which makes one age per polygon.
- **A global age map for Mars, planned.** Bland et al. (43rd COSPAR Scientific Assembly, abstract B0.2-0003-21) describe automated crater detection on the global CTX mosaic (5 m/pixel) as a route to a high-resolution age map. The abstract presents no global map and no data release. It reports a 2 Ga model age for the dark floor unit at Jezero. It also notes that the craters >1 km in Robbins and Hynek (2012) could give a low-resolution age map, which is the kind of map we built.
- **A global crater density map for Mars, released.** The same group published a density map of craters <300 m at 0.05°/pixel from ~90 million automated detections ([Lagain et al., 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8566585/)). It shows crater density and secondary-crater rays. Model ages are given only for 19 candidate meteorite source craters and their surroundings. We found no later age map from this group.
- **Individual Martian craters.** Lagain et al. (2022, EPSL 579, 117362) dated 521 craters ≥20 km from small craters on their ejecta and list ages for the 49 younger than 600 Ma ([open copy](https://arxiv.org/abs/2112.15274)).
- **Individual lunar craters.** [Yang et al. (2020)](https://pmc.ncbi.nlm.nih.gov/articles/PMC7755906/) assigned 18,996 lunar craters ≥8 km to five lunar systems and released the catalog. [Hoover et al. (2025)](https://www.hou.usra.edu/meetings/lpsc2025/pdf/2491.pdf) convert the degradation of lunar craters 1–5 km across to model ages and use them to date geologic units.
- **Venus.** [Xie (2018)](https://escholarship.org/uc/item/9v0394rq) maps relative age on Venus from crater density and crater halos. An earlier version of this summary did not say that this work is about Venus.

References: `hartmannCrateringChronologyEvolution2001`, `robbinsNewGlobalDatabase2012`, `tanakaGeologicMapMars2014`. Michael (2013) and Ivanov (2001), which `mcgraph/ages.py` already uses, were not checked against Rumil; a search for Michael (2013) returned nothing.

## Files

| File | Contents |
| --- | --- |
| `age_surface_d3.tif` | Map at 0.125°: median, 16th, and 84th percentile age (Ma), crater density per 10⁶ km², crater-floor flag |
| `cells_d{1,3,5,10}.csv.gz` | Terrain ages per cell for minimum diameters of 1, 3, 5, and 10 km |
| `holdout.json`, `simulation.json`, `summary_d*.json` | Test results |

Rerun with the `earth-engine` environment: `scripts/age_surface/{simulate_test,holdout,build_surface,make_figures}.py`. The model is in `mcgraph/agesurface.py`. The whole set takes about 15 minutes.
