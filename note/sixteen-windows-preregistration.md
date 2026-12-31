# Preregistration for recurrence across sixteen windows

The input is [Equation (22), page 23](../output/pdf/partner-coverage.pdf#page=23) at a47c41db63377a9488a55290b9d2b1ae38a2101c. The earlier two-prefix single-window studies, their state counts and their limitations are known. No new recurrence counts have been run. Commit and push this plan before running them.

## Hypothesis and proof target

I expect an exponential bound on the upper tail of the number of windows with many admissible transitions of a common type on a single start in the height range of Theorem 9. The majority and activity requirements may account for most of the restriction. I will look for a count using the actual states on a path, allowing partners to change, and test whether removing these gates leaves a plausible upper estimate. A bound on the sum of the three degree populations suffices. A large degree population need not imply a large high tail. The finite forecasts below are separate from the full-graph hypothesis.

## Deterministic design

Use m = 72, 76, 80. Put n = 2m, t = 3m/4 and L = 2^(m-t). Use two fresh length-t parity prefixes, all ones except for zeros at zero-based positions (t-6,t-5) and (t-8,t-7). Enumerate all L lifts of each. Retain the exact S starts with W_n = t-2 + floor((n-t)/2), continuing through 1. Keep multiplicity and use the true integers at n and 2n. The terminal classification is never used to form a state.

Use 24 disjoint two-query windows beginning at i = floor(2m j/24), j = 0,...,23. Reset local information and earlier mark count at each entrance. Group by a_i (W_n is fixed). For the first calculation always apply the graph without activity, state-size or majority gates. Use the phase bins and ordered pair mass of the input paper, both prefixes pooled for each state, cell cut d >= 2^(0.073m), degree deletion at 0.0001 d, length cut and three exact tests. Use observed support on at least one prefix. Match as in the [original finite plan](ten-histories-preregistration.md) with the actual entrance weight and time, including zero-weight candidates. Block size is 2^ceil(0.04m). At the next query refine also by the first bit, bin and graph mark. Only second states with earlier mark one are needed to test simultaneous marks. Use all current voters there, including both possible current bits and all current bins.

For each start and window count final graph neighbors of each type 0, 1, 2 and 3 for these two successive queries, retaining only starts marked at both. Type 0 passes twice. Types 1 through 3 first fail the specified earlier test and then pass. An unmatched earlier gap never witnesses a change. A hit requires at least 0.00001 times the second cell size in partners of that type. Also repeat the threshold at 1% of cell size. Keep a mask of windows for each start. One window can hit several types. Partners may vary with the window.

Report cumulative counts for each of three versions. The first is the ungated calculation. The second also requires a_l >= 0.55 l at both queries l = i,i+1. The third adds strict odd majority above 55% in both pre-query states. The tests can be layered on the same marked paths since a failing first gate precludes a hit and a passing first gate leaves the marked second state unchanged. No automatic marks, full support threshold, depth cutoff, earlier-window mark totals, within-window repetition or extension tests. These are local diagnostics only. A finite hit reflects one transition.

Report the full recurrence distributions and counts at 16 for all retained starts, high starts, and those satisfying both height restrictions on page 23. Also compare the mean number of unordered pairs of hit windows per start with the sum of products of the per-window marginal rates in the same population. This product reference is a diagnostic only. All registered comparisons use both prefixes together, all retained starts, and the original partner threshold unless specified. Each item is one conjunction. A required empty denominator is inconclusive unless another comparison in that item fails.

## Forecasts

1. At every length the ungated count of start-window hits for type 1 exceeds each of types 0 and 3. Type 2 has no hits.
2. At 80 at least one start hits a single type in at least 16 windows without gates.
3. Across all lengths no start reaches 16 for a single type after both activity and majority are imposed.
4. At 80 activity alone removes more than half of all type 1 start-window hits but leaves a higher mean hit count among high starts than among all starts.
5. At 80, with activity alone, the mean number of pairs of type 1 hit windows is at least 1.25 times the product reference.
6. At 80, without gates, raising the partner threshold to 1% removes at least half the starts reaching 16 for type 1, with a positive baseline required.

Record every outcome. Treat any other tests as exploratory. Do not infer an asymptotic rate or sampling significance from these counts.
