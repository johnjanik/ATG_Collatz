# Preregistration for ten fixed Collatz histories

The input is [Theorem 4 on pages 12–13](../output/pdf/companion-switching.pdf#page=12) at e653769b8d8f1feed6db8867da7762bc314b327c. The earlier small-shell census, earlier sampled deficits at a single query and their limitations are known. The two changes of the same ten histories below have not been measured. This file is to be committed and pushed before generating these data.

## Mathematical hypothesis

For every fixed positive rho the fraction of S consisting of high starts with at least rho m within-window successive graph transitions introducing at least half new neighbors is exponentially small. I will try to prove this using the three possible earlier failures, the exact gap weights and common integer partners. The original graph uses the full S and the 100,000 windows. I will also examine what must be bounded in the persistent case to obtain exponential decay of the full high fraction.

## Deterministic finite test

Use m = 76, 80, 84. Set n = 2m, t = 3m/4 and L = 2^(m-t). Use two dense surviving first-t parity words, all ones except for zeros at zero-based positions (t-2,t-1) and (t-4,t-3). Invert each modulo 2^t and enumerate all L lifts in the shell. Keep the genuine S starts with W_n = t-2 + floor((n-t)/2). Compute the true integers at n and 2n, continuing through 1. Count starts with multiplicity and save exact sums. The choice of high or low continuation must never enter gap counts.

Use three consecutive continuation queries j = 0, 1, 2 in one window. At j take the entire preceding record of j odd votes with phase bins all 3. Report the current odd fraction before the current cell refinement. Pool both prefixes to form the weights, separating cells by prefix and current bin. For each positive absolute lift gap use the ordered pair weight summed over cells, each ordered pair receiving 2^(-ceil(log2(cell size))). Include opposite parities in the uncut total. The common normalization by the size of S cancels.

Build the balanced matching groups from Theorem 6 of Recurring multiplicity deficits in this window. Use signed displacement from the nearest half-integer of 3^W_n g / 2^(n+j+1-t). Keep |displacement| < w*, where w* is the maximum elementary interval width after the previous record and current bin grid. Use both signs of the displacement separately. Include zero-weight candidates. Keep A = 2^v2(g) 3^v3(g) at most 2^(0.18m), the unit modulo 6Q, Q = 6^ceil(m/100), and exact A. Bin L-g by dyadic bands subdivided into 2^ceil(0.004m) equal parts, w* minus absolute displacement and F by dyadic bands each subdivided into 2^ceil(0.001m) equal parts. Bands and subdivisions are open on the left and closed on the right. F is the sum of positive parts of elementary widths minus absolute displacement. In each resulting rectangle sort each parity sign separately by signed displacement, then gap. Match successive full blocks of 2^ceil(0.04m) on both sides. Ignore remainders. The positive cut requires g > 2^(0.071m) and observed support on at least one of the two prefixes. Use uncut negative weights. Test the three comparisons exactly and use first failure order on page 5 of the input. Unmatched gaps and missing positive support are separate outcomes.

This is a local test of arithmetic comparisons. It uses an enlarged window, a prescribed two-prefix population and a relaxed support cut. Do not require a 55% voter majority, full-population support, graph marks, minimum degree or graph deletion. Report whether the odd fraction would pass. Do not infer frequencies on S or a direct test of the asymptotic theorem.

## Fixed anchors and witnesses

For each prefix use every anchor following three odd votes in bin 3. For a change j-1 to j, candidate partners are all other lifts of this prefix following that same path through j inclusive. A new edge of color c needs a matched, supported positive gap failing comparison c first at j-1, then passing the entire comparison at j. At both transitions retain individual colors. Count edges and anchors. A pair of partners, one per transition, witnesses an anchor when both new edges of that anchor have the same prescribed color. Require the two partners to be distinct. For each prefix and color maximize the number of simultaneous anchors over these ordered pairs. Also maximize separately over high anchors and high anchors of one common final weight W_2n. Count the number of witnessing pairs with at least ten such anchors in each version. Keep an integer example at each nonzero maximum, choosing the least partner pair in lexicographic order, then least final weight when applicable and the first up to ten anchors in lift order. Never multiply marginal rates to obtain the joint count.

## Forecasts

Each item is a conjunction. A zero denominator is inconclusive.

1. All nine unrefined state odd fractions are between 45% and 55% inclusive. At each length there are at least ten high anchors across the two prefixes before testing changes.
2. Pooling lengths and prefixes, at each of the two transitions there are at least 100 new edges of the first color, and more first-color edges than the other two colors combined.
3. At m = 84 at least one pair of partners witnesses ten simultaneous anchors of one color in the unrestricted anchor test.
4. Across all six prefix families no single pair witnesses ten high anchors of a common terminal weight with the same color.
5. At m = 84 at least one pair witnesses two or more high anchors of one color, allowing distinct final weights.

Report all outcomes, including failed predictions. Any changed matching rule, longer shell, new path, further conditioning or control beyond this design is exploratory. Agreement with a finite forecast cannot establish the asymptotic hypothesis.
