# Preregistration for translated lift gaps

Base b8fef89. The old measurements at the last query of the first and last quarters used J = 4. They inform the hypothesis. This study uses J = 32 at **every** nonempty query and computes the exact prefix support cutoff in (27) of *Signed differences in sparse prefixes*. Some early queries coincide with the coarser partition. No new counts have been run for this study.

## Population

Use complete shells m = 24, 28, 32, 36, 38. Keep the map, sparse gate at t = floor(3m/4), heights, original block eligibility and exact terminal iteration from the previous study. At these sizes each nonempty piece of the 32-part partition is one bit. For each absolute time b from 2m to 4m-1, entrance weight r = W_b and signed lift difference g, form (19) with d = 0. Keep each integer start, including repeated states. Use the eight phase intervals and dyadic pair factors. Count distinct earlier prefixes supporting each gap at this b,r across all phase intervals.

For the primary transport comparisons delete only the diagonal. Form a separate distribution for (27) by retaining only absolute gaps greater than 2^(0.071m) supported in strictly more than 2^(0.534m) prefixes. Use exact integer tests. The asymptotic estimates for these removals need not be effective on these shells.

## Hypothesis and comparisons

I expect that even the first common translation usually finds substantial partner weight. Its phase error should impose a measurable cost. A family of allowed translations should perform better. For each b,r let f be the off-diagonal weight on signed gaps, zero off its support.

* A is the sum of min(f(g), f(g-k)) over g for the least positive integer k with distance of k times omega from a half-integer at most 1/16. Here omega = 3^r / 2^(b+1-t).
* B takes the same overlap at the k with smallest such distance among 1 through 2^floor(m/8), breaking ties by smaller k. If none qualifies, use the first shift as in A.
* C is twice the maximum mass paired between positive and negative signs when the difference of the gaps is any signed shift satisfying that same 1/16 phase test, without a distance bound.
* D is twice the maximum mass paired between opposite signs without the phase constraint. For C and D split weights as needed.

Pool numerators across b,r, then divide by the pooled off-diagonal mass, separately for each m. E is the pooled diagonal fraction of the original total weight. T is the fraction of off-diagonal mass retained by both cutoffs for (27). No exchange of mass between b,r is allowed. The asymptotic conjecture is exponential decay of the signed excess after the cuts, with no expectation of exponential invariance under the first single shift.

1. A exceeds 50% at 32, 36 and 38, and stays below 90% at 36 and 38.
2. B exceeds A at 36 and 38, by at least 3 percentage points at one or both.
3. C exceeds 85% at 36 and 38 and exceeds A by at least 10 percentage points at both.
4. D minus C is below 5 percentage points at 36 and 38.
5. E decreases from 32 to 36 and from 36 to 38. T is below 50% at both 36 and 38.

Score each item as one composite. Use exact ratios, treating a zero denominator as inconclusive. Report misses and any changes. Other comparisons, including per-block trends, support bands, distance-limited variants or additional shells, are exploratory. Agreement with these forecasts cannot establish a uniform exponent.
