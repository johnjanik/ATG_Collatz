# Sparse occupancy in the positive Collatz shell

This continues [Equation (27), page 24](../output/pdf/sixteen-windows.pdf#page=24) at 18072143770381af365078ad42825457b36e6272. I know the repository's earlier shell totals through 34 and its two-prefix local experiments. I have derived candidate asymptotic bounds by selecting intervals starting at height minima. No new joint counts for this design have been computed. Publish the plan before running them.

## Hypothesis

Excess agreement among the surviving, widely separated lifts will be small after accounting for the actual weight in each intervening segment. The finite test uses four individual bits in place of the sixteen long words, as the original windows mostly have zero length at these sizes. It cannot certify an asymptotic rate.

## Census

Use complete shells at $m=24,28,32,36$, with $n=2m$, $t=3m/4$, $L=2^{m-t}$. Take $S,N,B_m,w,N_w,v$ and the two height tests from pages 2–3 of the paper above. Use exact iterates through 1, preserving every starting vote.

For each prefix $w$ call a retained start sparse if every progression containing its lift index inside $[L,2L)$ of step $2^e3^b$, $e,b\ge0$, and length $V\ge2^{0.075m}$ has strictly fewer than $V^{0.989}$ indices in $S_w$. Check the comparison by integer powers. Use all $S$ starts for the densities and $N_w$.

Form unordered pairs of distinct sparse starts with the same prefix, both passing the two height tests, with equal $W_n$ and equal $W_{n+j n/4}$ for $j=1,2,3,4$. The four test bits are the first parities of the four continuation segments, at $n+j n/4$ for $j=0,1,2,3$. Count agreements on all four. Tabulate all pairs, those with $g=|v-v'|>N_w^{1.01}$ and those with $u=g/(2^{v_2(g)}3^{v_3(g)})>N_w^{1.01}$. Also report these counts separately among high pairs. The common weights force high status to agree. Do not remove pairs with equal final integers.

For each pair, the independent uniform rearrangement of both words within their four segments, fixing each segment weight, predicts agreement probability $\prod_{j=0}^3 (p_j^2+(1-p_j)^2)$ for the four bits, where $p_j$ is the odd fraction in segment $j$. Sum over pairs. This control uses later information, so it is retrospective. Also report the unconditioned fair reference $1/16$.

## Finite predictions

1. More than half of $S$ at 36 is sparse.
2. At both 32 and 36 the fraction of sparse starts that are high differs by less than 10% relative from the fair binomial tail with the actual high cutoff.
3. At 36 the unit threshold keeps between 10% and 80% of high pairs agreeing on all four bits, endpoints included.
4. At 36 passing from the ordinary gap to the unit threshold removes more than half the high pairs meeting the ordinary threshold and agreeing on all four bits.
5. At both 32 and 36 observed four-bit agreements on high pairs passing the unit threshold differ by less than 15% relative from the segment-weight expectation.
6. At 36 on those same high pairs the observed count exceeds the fair expectation by more than 15%.

Evaluate with exact arithmetic. Each numbered item is a conjunction. An empty denominator is inconclusive unless another part fails. Publish all outcomes, including failed predictions. Any additional comparisons are exploratory.
