# Preregistration for exceptional matching words

Base revision e1fcb09e76fcb01955afbc68374f19bea8ce05b8. This file is frozen before running new censuses or evaluating the new statistics. The earlier paper *Intermediate agreement in Collatz histories* is the source of the definitions and of Equation (27) on page 26. Its published data include the empty degree screens at 38 and 40 with two selected letters. These are prior information. The new lengths below fill gaps and go one step beyond 40.

## Hypothesis

At t = 2^(0.00159m), I conjecture that the sum of the per-word minima on the right of Equation (27) is exponentially small. I also expect that, on a small deterministic collection of selections, unusually full individual list cells will be more frequent when b jumps from two to three, while simultaneous high average scores in a common matching word will still be scarce. The second experiment changes the family of selections. It is not an evaluation of the original uniform-list average.

## Experiment A, the original population

Use all eight blocks and all eligible starts at m = 25, 27, 31. Keep S, N, V_j, the ordered parity block word x, q = 2^ell, b = ceil(m/20), the L whole outside letters, the score kernel and the central interval [0.256m,0.745m) exactly as in the paper. Keep one row per genuine start after mergers. Test the strict inequalities on the start and exact terminal integer differences by integer powers. Compute K_jx for each word, including its q/N^2 factor. Separately compute the full untrimmed degree bound U_x and population bound F_x with the sign calculation. Sum min(F_x/q,K_jx/t) over all blocks and words. Use rational enclosures for t, refining if a forecast is ambiguous.

For each occupied word define R_x = N K_jx / n_x, the mean restricted degree. Record the mass sum n_x/N of words reaching each of 0.5, 0.6, 0.7, 0.8, 0.9, 1 and t, by block. A repeated start can count once per block.

1. At each length the largest R_x is below 0.90, including the last block.
2. At each length the original sum of minima exceeds 1 despite the first prediction. A sum above 1 is a vacuous finite bound.

## Experiment B, two deterministic families

Use complete shells m = 33, 35, 37, 39, 41. At every block use V_j. Write the outside whole letters in cyclic order starting with the first whole letter after the block, then wrapping to the beginning. Keep the first 5b letters, numbered 0 through 5b-1. For i = 0,...,4 the consecutive design takes ib through ib+b-1. The interlaced design takes i, i+5, ..., i+5(b-1). These two collections use exactly the same positions. They have five lists apiece per block. The 41 shell uses three letters per list. No selected bit is inside the block. No assumption of independence is needed to define the measurements.

Use the full projected cell counts n_xiz including the anchor and all close partners, without the agreement cutoff. These dominate the corresponding counts with distance and agreement restrictions. For a row in cell x,i,z the normalized cell size is q 4^b n_xiz/N. For each occupied word and each design compare

* P_x, the average over the five lists i of the maximum normalized cell size over z,
* A_x, the average over i of q 4^b sum_z n_xiz^2 / (N n_x).

P_x bounds every row's five-list mean in that word. A_x averages those means over rows. For both quantities record the eligible mass above the same thresholds as in A, with equality included. The finite forecasts are as follows.

3. At m = 37, 39 and 41 every A_x is strictly below t in both designs. At 33 at least one A_x reaches t.
4. At 39 and 41 even the maximum P_x is below t in both designs. For each design the maximum P_x is higher at 41 than at 39.
5. For each design, in blocks 0 through 3, pool the row-list incidences by adding raw counts. The fraction with normalized cell size at least 1.02 is at least twice as large at 41 as at 39 and is below 0.10 at 41. A zero reference denominator is inconclusive.

All five predictions will be scored including failures. Record any incomplete run. Use no resampling or outcome-dependent stopping. Validate on smaller genuine integer orbits and against earlier counts. Additional statistics, new thresholds, bounds and analytic reductions are exploratory. A finite pass does not prove the asymptotic hypothesis.
