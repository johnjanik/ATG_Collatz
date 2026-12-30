# Preregistration for intermediate agreement

Base revision 8ee2da79576c5b0f50f2d8f700bd15c51903a227. This plan is frozen before calculating new agreement counts or computing the new reference. The previous paper reports pair histograms for m = 20, 24, 28. Those are validation data. In particular, we know its last-block ratio to a uniform outside-letter reference was about 1.07 to 1.10. Some one-row totals are also public, including the size of S at 32. None of those is a fresh prediction.

## Question and hypothesis

I conjecture that the maximum over the eight blocks of the weighted count in Equation (27), p. 29 of *Which high-weight histories recur?*, is at most 2^o(m). The weaker strict rate below 0.35(1-h(theta)) suffices. I suspect much of the late excess relative to uniform letters is forced by eligibility before the block. The arithmetic question is what remains after accounting for that restriction on both histories.

## Data and weights

Visit the complete positive shells m = 29, 30, 32. Use each of the eight blocks, with a_j = floor(2mj/8). Use S, N, k, V_j and the exact integer histories through 4m as in the previous note. Count ordered pairs of distinct starts in V_j with the same block entrance residue. Keep a histogram by A, the number of common whole letters outside the block, omitting straddling letters. Retain both the unfiltered pair counts and the distant counts requiring absolute input difference above 2^(0.47m) and absolute terminal difference above 2^(0.25m). Test these inequalities exactly. No resampling of merged orbits or quotient changes.

Let L be the number of whole outside letters, b = ceil(m/20), and w(A) = 4^b binom(A,b)/binom(L,b). The middle interval is 0.237m <= A < 0.8m. For distant pairs use K_mid = 2^(block length) times the weighted middle sum divided by N^2. Also record K_far with weights one and no interval cutoff. Use all three lengths for each forecast. Keep misses and report any incomplete run. No outcome-based stopping. Any further diagnostics are exploratory.

## Two comparison laws

With the distant pair count held fixed let p0 be the expectation of w(A) on the middle interval for A distributed as Bin(L,1/4), taking zero elsewhere. Define pV in exactly the same way under the following law. Draw two independent sequences of 2m fair bits, each conditioned to have enough ones before the block to belong to V_j. Impose identical block bits. This does not affect the available outside letters. A single unpaired bit before the block still counts toward eligibility. Compute the law exactly by counting pairs of prefixes by their weights and letter agreements, then adjoining independent letters after the block. Neither comparison conditions on terminal separation in the random words. The actual pair count already incorporates separation.

Write R0 = K_mid/(K_far p0), RV = K_mid/(K_far pV). Also compare the full observed distant agreement law with the second reference by total variation (half the sum of absolute differences). The two ratios and the variation use the same matched distant pairs and are diagnostics, not independent replications. A zero denominator is inconclusive.

## Predictions

1. The maximum K_mid over all 24 new block counts is below 0.9. The maximum within each length occurs in blocks 0 through 4.
2. In the last block R0 exceeds 1.04 at each length. At the first block the absolute departure from one is below 0.005 at each length.
3. Conditioning on eligibility removes at least 90 percent of the last-block absolute departure from one at each length, measured by |RV-1| <= 0.1 |R0-1|.
4. Across all 24 counts the largest |RV-1| is less than 0.005. Total variation is below 0.003 in every block.
5. The sum of K_mid from A >= 0.5m divided by the sum of K_mid across the eight blocks is below 0.05 at each length. This is a weighted fraction, not a frequency of pairs.

Validate against direct smaller shell orbits, aligned and unaligned cuts, the previous pair counts and a direct check of the conditional reference at small sizes. Finite agreement with the model would not establish a uniform asymptotic estimate.
