# What graph mathematics can show about Martian craters

Prototype, December 16, 2026. This analysis uses the published graph (83,370 linked craters, 77,661 relations) and changes none of the published results.

## Results, ranked by scientific value

1. **Superposition alone orders very few craters.** It orders 0.0011% of all pairs of craters ≥10 km. The age surface orders 4.5% of those pairs with ≥95% confidence.
2. **Ejecta relations would deepen the record without unifying it.** With every ejecta pair linked, the largest cluster would hold 16% of the craters. The longest chain could grow from 5 to 12 craters.
3. **The graph identifies the best craters to date.** Dating 1,000 well-chosen craters would set an age bound on 26% of all linked craters.
4. **Zero cycles limits random direction errors to about 1%, with a large blind spot.** The check cannot detect a bias toward calling the smaller crater younger.
5. **Existing relations already order 50 of the 11,025 unresolved overlaps.**

Community detection, spectral methods, and order dimension add little for this graph, for the reasons given below.

![Graph prototypes](../../figures/graph_math/fig_graph_math.png)

## The graph in plain language

The graph is a family tree of craters. Each arrow runs from an older crater to a younger one that formed on it. Two craters can be compared only when a path of arrows connects them, so two craters in the same cluster may still have no known order. Mathematicians call this a partial order: some pairs are ranked and the rest are open.

## Prototypes

**1. How much order is known (linear extensions).** Many complete timelines agree with the same set of arrows. Counting those timelines measures what remains unknown. The graph orders 81,146 of 74 billion pairs and supplies 0.4% of the information needed for a complete timeline of the catalog. For Mars, this means global history must come from crater densities, and superposition supplies local sequence. The age-surface figure assumes independent errors between craters, so treat 4.5% as approximate.

**2. What would link the clusters (connectivity).** We added the 11,025 unresolved overlaps and then the ejecta and touching pairs, starting with the closest. The largest cluster grows from 1.6% of craters to 3.7% at 1.8 crater radii, 9.5% at 2.0 radii, and 16% at 3 radii. At 3 radii it includes 23% of craters on Noachian units, 5% on Hesperian units, and none on Amazonian units. If the smaller crater were younger in every ejecta pair, the number of ordered pairs would rise from 81,146 to 498,130 and the longest chain from 5 to 12 (after dropping 153 links that would form cycles). That assumption is an upper case, because some small craters are buried by the ejecta. Orienting ejecta pairs from imagery is therefore worthwhile for local sequences, and a single global sequence still requires ages.

**3. Which craters to date first (leverage and centrality).** A crater's leverage is the number of craters known to be older or younger than it. One absolute age would bound all of them. Dating the top 10, 100, and 1,000 craters <200 km across would bound 1.6%, 8%, and 26% of linked craters. The leading target is 06-1-018072 (199 km, 0.6°N, 304.8°E), with 170 younger craters. Betweenness, which counts the paths through a crater, favors craters in the middle of a sequence. The leaders are 06-0-003688 (149 km, 16.1°N, 347.0°E) and 10-1-006424 (95 km, 21.9°N, 12.4°E); each has both older and younger neighbors, so one date would give bounds in both directions. `dating_targets.csv` lists the top 200 craters 20–200 km across.

**4. Cycles as an error check.** A cycle would mean A is older than B, B is older than C, and C is older than A, which is impossible. The graph has none. When we reverse rim-overlap edges at random, the chance of finding no cycles falls below 5% at an error rate of about 1.2%. Only 270 of the 15,686 rim-overlap edges have a second path that tests them, and all 270 agree. In every one of these the smaller crater is the younger. Errors toward "smaller is younger" never create a cycle, so this check says nothing about them. The image checks remain the main evidence for edge direction, and the 1% figure should not be quoted as the overall error rate.

**5. Orders that follow from existing relations (transitivity).** If A is older than B and B is older than C, then A is older than C. This rule orders 50 of the 11,025 unresolved overlaps (6 with the larger crater younger) and 2,478 of the 291,097 ejecta pairs (4 with the larger crater younger). These pairs are free labels for the planned image classifier.

**6. Height and width.** The longest chain has 5 craters. The largest set of linked craters with no known order among them has 65,275 members, or 78% of linked craters. The graph is broad and shallow, which is consistent with result 1.

**7. Communities.** In the largest cluster (6,146 craters), a standard method finds 40 groups, and 84% of the links in an average group touch its largest crater. The groups restate which large crater the others sit in. Removing the 1,088 km basin 07-4-043926 splits the cluster into 2,266 pieces, the largest with 3,632 craters.

## Methods surveyed

| Method | Plain meaning | What it could show about Mars | Status |
| --- | --- | --- | --- |
| Linear extensions, ranks | Count the timelines that fit the arrows | How much history is recorded | Prototype 1 |
| Connected components, percolation | Which craters join into one cluster | Whether a global sequence is possible | Prototype 2 |
| Leverage, betweenness | Which craters touch the most sequences | Targets for dating | Prototype 3 |
| Cycle analysis | Look for impossible loops | Errors in edge direction | Prototype 4 |
| Transitive closure and reduction | Add implied arrows or remove redundant ones | Free orders; the reduction is already published | Prototype 5 |
| Longest chain, depth | Most craters stacked in sequence | Saturation and crater loss; already in the paper | Done before |
| Width, antichains | Largest set with no known order | Breadth of the record | Prototype 6 |
| Community and spectral structure | Groups with many internal links | Repeats containment in large craters | Prototype 7; low value |
| Order dimension | Number of rankings needed to encode the order | No physical meaning identified | Not run; low value |
| Message passing on the graph | Pass age information along arrows | Crater and terrain ages | Used in the age surface |

## Next steps

1. Orient the ejecta pairs out to 2 crater radii, where the largest cluster grows fastest.
2. Compare the dating targets with craters that have published model ages.
3. Extend the blind image check to overlaps called "smaller is younger," the errors that cycles cannot detect.

Files: `survey.json` (all numbers), `dating_targets.csv`. Rerun with `scripts/graph_math/survey.py` (after the age surface) and `scripts/graph_math/make_figure.py`.
