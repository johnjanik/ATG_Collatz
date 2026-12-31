# Preregistration for partner-list coverage

The starting point is [Equation (20), page 17](../output/pdf/ten-histories.pdf#page=17) at 10e2a101a0f8ce8bfe22cd43b789a6dbca552136. I know the previous scans at 76, 80, 84 and 96, including the high-only list counts for changes at 96. This plan precedes new counts. It will be committed and pushed before the new calculations.

## Mathematical question

For each type c from 0 through 3, can the coverage requirement in U_c impose an exponential penalty beyond having enough admissible positions? My working hypothesis is that it cannot in a band of sufficiently high terminal growth, even on the full graph. I will try to give a quantitative converse there, bound the four populations outside that band and seek a separate bound on the occurrence of the required transitions. I will distinguish any implication for high continuations from one for all starts. A second hypothesis is that near-complete two-position coverage in the restricted calculation remains rare when all terminal weights are included. The registered tests below concern only the finite prediction.

## Data and conventions

Use the previous [exact scan design](ten-histories-preregistration.md), including the three queries, full voter weights within the two-prefix sample, integer cutoffs, matching and prescribed path. New runs use m = 88, 92 and 96. At 88 and 92 take the same last-two and fourth/third-from-last zero positions as before. At 96 use two fresh prefixes, with zeros at the zero-based positions (t-6,t-5) and (t-8,t-7) instead, all other bits odd. Call these three runs the fresh runs. Separately run the same new analysis on the original two prefixes at 96 as a reference and check the old totals. No forecast uses that reference. Do not pool across runs when computing any gap weight.

Every anchor follows the three odd votes with bin 3. At transition j-1 to j a possible partner is another lift of the same prefix following the prescribed answers through j, with a passing gap at j. At j-1 require success for type 0 or explicit first failure c for types 1, 2 and 3. For the second transition also require membership in a complete matching block at query 0 for types 1, 2, 3, in keeping with the earlier matching provision of Lemma 1. Keep a separate version without this extra requirement for comparison with the previous high-only results. No graph pruning, full support cut, majority gate or automatic marks. Report each state odd fraction. This does not simulate a full-graph schedule.

For each anchor x and each type use all ordered partner lists, one partner at each transition of that type. Repetitions remain in the denominator. A repeated partner cannot extend. For a distinct list form the set of all anchors with the same prefix and the same final weight as x for which the list works. Use exact integer endpoints and check the height floor min s_i >= -0.74 m through time 4m on the anchors. A list covers x at level r when that set contains r distinct floor-passing anchors including x with pairwise terminal distances at least 2^(0.53105m). Count coverage at r = 2, 5 and 10. Also count level 10 without the distance test, keeping the floor. Preserve all anchor starts even after a merger. No future filter enters the partner sets. Analyze all weights first and report the high and low parts separately. A zero list count gives an undefined coverage ratio. Report incidence-weighted coverage, equal-anchor averages and the distribution of anchor fractions. Record zeros separately from undefined fractions.

## Finite forecasts

Use the version with earlier matching and both prefixes together at each length. Unless stated otherwise take all weights and level 10 with height and distance. Each item is one conjunctive forecast. A required undefined ratio makes the item inconclusive unless another part fails.

1. Each of the nine fresh state odd fractions is between 45% and 55% inclusive.
2. Types 0, 1 and 3 each have nonempty list populations at every fresh length. Type 2 has no lists at all three lengths.
3. For types 0 and 1 the pooled incidence-weighted coverage at 96 exceeds that at 88, separately for each type.
4. At 96, type 1 has higher incidence-weighted coverage than type 3 and higher incidence-weighted coverage on all anchors than on high anchors.
5. In each fresh run and for each type with lists, fewer than one percent of anchors with lists reach coverage 3/4. This is the two-position analogue of 1 - 2^(-f).
6. At 96 removing only the terminal distance rule raises the incidence-weighted type 1 coverage strictly but by less than one tenth of the unseparated rate.

Report every outcome and separate subsequent exploration. All counts are deterministic, without sampling significance claims. The true f is only one at these lengths and the true windows are too short. The experiment measures local compatibility and cannot establish the asymptotic hypotheses.
