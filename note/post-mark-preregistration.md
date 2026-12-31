# Preregistration for signed drift after the mark threshold

Base commit 86f972018beed637cb883c18f12af219eb1ebacc. This freezes the hypotheses before new computations. The earlier small-shell counts and m = 14 example, the reported deficit experiments and the fact that the mark rate is below one mark at those sizes are known. Existing shell totals can be used as cross-checks. New observables are the two half-word pair counts and the level-crossing decomposition below. Logs are binary.

## Mathematical hypothesis

Use the notation of [the review](paths-review.tex). Take all eligible starts S with unit multiplicity, even if trajectories meet. Keep iterating through 1. Write U,V for the two consecutive m-bit halves of the continuation, and use U on S and V on the subset with weight(U) < theta m. Call these row populations A and D. The denominator in both pair statistics is N squared, N = |S|. For a half-word write x_j = 2 bit_j - 1. My working hypothesis is that the exponential growth rate of each of

    M = sum_{x,y} product_{j=1}^m (1 + z x_j y_j) / N^2,    z = 3/25,

is below

    R = 2 theta log(1+l) + 2 (1-theta) log(1-l) - log(1+l^2/z),    l = 13/1000.

The sum is over ordered rows of the indicated population, with replacement. This is a sufficient hypothesis to investigate, with no claim that measurements can prove it. The goal is to remove the effect of identical and nearly identical words by the capacity argument in Proposition 1 and to bound the remaining positive drift. Test the signed score separately to avoid treating a future label as a prediction.

## Complete shells

Use m = 16, 18, 20, 22, 24, 26. Enumerate S and its exact integer continuations. Tabulate both full ordered Hamming histograms, including diagonal pairs. Report the contributions at distance zero, at distance at most floor(m/20), and the full moments. Measure the page-7 signed sum for the all-mark version, and report whether every row crossed by the first query through the automatic rule. For a finite state requiring graph decisions, use the original dyadic partitions with left-closed intervals and ascending gap tie breaks. If proving that all first states mark automatically suffices, later marks need not be simulated. Report the full signed sum and the band |k-a_i-1-.55(2m-i-1)| <= .01m separately. Report B, N and integer endpoint checksums. No attempt to fit a rate from these shells.

## Longer exact trajectories in one specified family

For m = 64, 96, 128, 192, 256, 384, 512, 768, 1024, 1536, 2048, 3072 draw two independent pseudorandom batches. Take 8192 accepted starts per batch through 1024 and 4096 thereafter. Seed Python random.Random with 861972000 + 10*m + batch (0 or 1). Each proposal samples the zero positions by sample(range(m), m-w) with w = ceil((2/log2(3)-1/2)m), using an independent proposal after a rejection. Recover the unique start in the shell with this parity word. Retain iff it belongs to S. This samples with replacement on a prescribed first-m weight slice, motivated by the realization construction. Do not remove duplicates. The all-S graph and its global cutoffs are unavailable in this experiment.

Let tau be the first i in [0,2m] with a_i - .55i >= .0135m, or infinity. Include a vote starting at i = tau, using only previous bits. This is a proposed substitute for the purpose of the signed total, not a graph simulation. Record crossings, highs, full and band-limited signed totals, mean binomial tail at entry (zero for no entry), and exact integer endpoint checksums. Compare crossing probability with the exact fair-bit walk of 2m steps at this same boundary. Record first-m and second-m continuation weights. No optional stopping or retuning of the boundary. This design has no power to verify exponentially small rates on the entire shell.

## Finite forecasts

Score each numbered prediction as a conjunction. All inequalities below are strict. Publish failures. A zero denominator makes its comparison inconclusive.

1. At 22, 24 and 26 both full moments are below 2^(Rm). This normalizes the V moment by N squared even though it uses D only.
2. In each of those three shells the distance-zero contribution on V exceeds its own diagonal contribution by a factor greater than 2. Compare actual counts, without the kernel factor.
3. In those shells the absolute full post-mark signed total exceeds the absolute band-limited total, and the full signed total is negative. Both totals include the factor 1/N.
4. At 64, 96, 128, 192, 256 and 384 in each batch, the level-crossing probability differs from the fair probability by less than 0.03. In each batch the probability at 768 is below one quarter of its value at 128.
5. Pooling the two batches separately at each of 64, 96, 128, 192, 256, 384, the full signed total after level entry is negative. At 768 and 1024 together there are at least ten level crossings across batches and fewer than five highs in total.

All further comparisons are exploratory. These forecasts are descriptive checks, with no p-value threshold. Report whether the comparison is for S, a restricted population or a fair walk. The theoretical goal remains an unconditional exponential upper bound on the positive part of the page-7 sum.
