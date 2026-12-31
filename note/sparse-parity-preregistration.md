# Preregistration for sparse signed parity correlations

Base e3104239a151d9e35af41ece173f8b4ff85f603a. This freezes the questions before the new calculations. The prior [Johnson paper](johnson.tex), the previous shell counts, the weight-slice results at other lengths and the fact that few high continuations appeared in the previous long draws are known. The signed averages at the lengths and degrees below are new measurements. Logs are binary.

## Mathematical hypothesis

Use [Equation (25) on page 22](../output/pdf/johnson.pdf#page=22). Take n = 2m continuation bits from the actual Y after the eligible past. Write j = 2 floor(n/2000), a for the continuation weight, and p_j(a) for the normalized coefficient of degree j in (1-v)^a (1+v)^(n-a). Thus C_j is the average over all j-element sets of positions of the parity sign bias over starts. Never discard the low-weight or negative terms in measuring it.

My working hypothesis is that the positive part of C_j on the full eligible shell has a strict exponential saving relative to 0.115^j. I will try to bound it, sharpen the minorant and separate any obstruction from the reflected low-weight tail. The average over selectors is exactly a function of the distribution of a. A small signed sum in ordinary samples cannot resolve a rare part of that distribution. I will also look for conclusions that still apply if the original even-degree test is stronger than necessary.

## Registered populations

Keep iterating through 1. Count each eligible start once per draw or lift, even after a merger. Use the original S and retain the exact integer quotients at 2m and 4m. Record weight histograms and endpoint sums, not just a histogram of selected signs.

1. Complete shells m = 18,20,22,24,26,28,30. Here j = 0 and the literal test is trivial. Use auxiliary degrees 2,4,6. At degree 2 also compute every separate selector bias, the number of positive, negative and zero biases, the mean square and the maximum absolute bias. Check the mean against the normalized polynomial.
2. At m = 1000,2000,3000,4000,6000,8000 take two independent batches b = 0,1 of 8192 accepted starts at W_m = ceil((2/log(3)-1/2)m). Propose independent uniform parity words at this weight, invert in the shell and accept exactly on S. No deduplication. Use the literal degree j, averaging all selectors by the polynomial. Also compare 256 random selectors for each length, with replacement across selectors, each a uniform j-subset of the n positions. Use the same list for both batches, independent of the starts.
3. At the same six lengths draw 16 surviving first-(m-10) words at weight ceil((2/log(3)-1/2)m)-5 with replacement. Survival here means through m-10 only. Enumerate all 1024 shell completions of each word and retain every eligible lift. Keep empty families. Pool by eligible lifts at each length. This population shares long prefixes. It is separate from experiment 2 and no independent-row standard error applies to it.

Use C++ std::mt19937_64 with seeds 250310000 + 10*m + b for experiment 2, suffix 2 in place of b for its selector list and suffix 3 for experiment 3. Generate each subset by a partial Fisher-Yates shuffle of the increasing list of positions from index zero, taking the chosen entries off the front. Sample zero positions for fixed-weight words. To draw in [0,d), reject generator values below 2^64 mod d, then take the remainder modulo d. Use a fresh permutation per draw, with no random calls for the integer iteration.

## Measurements and forecasts

Compute signed and absolute averages, the contributions by sign and by side of the middle weight, the high and reflected tail counts, and the signed average scaled by 0.115^j. For a population of size M define Z_j = sqrt(M binom(n,j)) C_j. This is the fair independent-word reference scaling. It is descriptive for genuine starts. Use the exact rational sum before rounding. Score each item below as a conjunction. Report failures. Undefined ratios are inconclusive.

1. In the complete shells at 26,28,30 the mean square of the degree-two selector biases multiplied by the population size is between 0.75 and 1.5. At each of those lengths both signs occur on at least 35% of the selectors.
2. In each of the twelve independent fixed-weight batches |Z_j| is below 6. At least one batch has a positive C_j and at least one a negative C_j.
3. In the independent batches at all six lengths together there are no high or reflected-high rows. In each batch the mean of |p_j(a)| is less than 5% of 0.115^j.
4. For each independent batch the mean square bias on the 256 individual masks multiplied by 8192 lies between 0.6 and 1.5. In every batch the mean absolute bias on these masks exceeds ten times the absolute all-mask signed average.
5. At each length at least 12 of the 16 shared-prefix families have eligible lifts. At each length the pooled signed average has absolute value below 1% of 0.115^j. Among the nonempty families at that length both signs of the signed average occur.

These are finite comparisons with no fitted decay rate or significance threshold. Further choices of degrees, inequalities and population restrictions are exploratory. Neither of the long designs samples all of S.
