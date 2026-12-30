# Preregistration for recurring multiplicity deficits

Base 75e3ad4. This study follows (30) and Corollary 13 of *Multiplicities at translated gaps*. The previous complete tables through 38 and the first four positions at 40 and 42 are known, including the absence of any gap above both original cutoffs. They will serve as checks and exploratory comparisons. This registration precedes any new gap measurements.

## Design

Study m = 44, 48, 52, 56, 60, at the first continuation bit b = 2m, d = 0 and the smallest possible entrance weight r with 3^r >= 2^(2m). This is one class per shell. Draw two independent pseudorandom batches of 65,536 prefixes each, with replacement, uniformly among the R earlier words that stay above the height barrier through t = 3m/4. Draw ranks with Python random.Random(75030000 + 10*m + fold).randrange(R), folds 0 and 1, unranking with even before odd. No optional stopping. Each sampled prefix contributes all L = 2^(m-t) genuine lifts. Keep duplicates, and also samples with zero votes. Compute membership in S before the sparse gate, keep the trajectory floors and the exact terminal iterate. No fresh suffixes.

Use the Corollary 13 lists with P, Q, S0 as in Theorem 11. Restrict to A = 2^v2(g) 3^v3(g) <= 2^(0.18m), common integer interval, A and unit modulo 6Q. Retain empty candidates. Enforce the signed phase guard 1/16 and compare the positive rank i with negative ranks i through i+S0-1, with zero-based indexing. Use all negative weights before the length and support cuts. A complete comparison has all S0 arithmetic partners.

Pool pairs by absolute gap with both orientations and the previous dyadic weights. The mass denominator M is all off-diagonal weight in this class. For any gap estimate support by R times its observed prefix frequency. The plug-in positive test requires g > 2^(0.071m), estimated support > 2^(0.534m), complete comparison, positive weight and weight at least 0.001 M/L. Call this set F. The subset H additionally requires mean partner weight strictly below 0.9972 of its weight. Apply comparisons exactly. Use a simultaneous conservative lower support certificate in each batch, subtracting sqrt(log(2*5*32768/0.01)/(2*65536)) from observed frequency before multiplying by R, or a larger rational error. The confidence statement is under independent uniform sampling. It does not certify H.

## Hypothesis and finite forecasts

I expect the cutoff to become active, but a noisy or locally varying weight profile to give substantial raw deficits even if its aggregate signed excess is small. I expect many apparent deficits to persist independently. Score the following five composites on folds 0 and 1 separately unless otherwise specified.

1. At 56 and 60 in each fold, at least one positive gap passing the length test has certified support above the cutoff.
2. At 60 the weight of F exceeds 10% of M in both folds.
3. At 60, H carries between 25% and 85% of F's weight in each fold.
4. At 56 and 60, more than 55% of the fold-0 H weight remains below the 0.9972 mean ratio at the same gaps and ranks in fold 1. Do not reselect on fold-1 support or size. A zero positive weight in fold 1 fails persistence.
5. At 60 there is a single signed shift that is deficient (partner strictly below 0.9986 of positive weight) in both folds at at least three different fold-0 H gaps.

Treat a zero reference denominator as inconclusive. Publish all outcomes, failures, changes and limitations. Calculations beyond these comparisons, including smoothed or reversed lists, alternative thresholds and structural controls, are exploratory. A finite result in this one class is neither an enumeration of the shell nor an asymptotic rate.
