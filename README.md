# Arithmetic tensor geometry and Collatz

## Sparse Collatz populations

[**Sparse Collatz populations** · 22-page PDF](output/pdf/sparse-occupancy.pdf) · [Preregistration at 396a97c](https://github.com/johnjanik/ATG_Collatz/blob/396a97c0f2949244f065134198b4b8cb0cd736ba/note/sparse-occupancy-preregistration.md) · [LaTeX](note/sparse-occupancy.tex) · [Data guide](note/sparse-occupancy-data.md) · [Checks](src/check_sparse_occupancy.py)

This develops [Equation (27), page 24 of *Recurrence across sixteen windows*](output/pdf/sixteen-windows.pdf#page=24). The new bounds count integer starts that actually occupy prescribed parity words. **Exponential decay of $B_m/|S|$ remains open.**

* [Theorems 3–5, pages 6–10](output/pdf/sparse-occupancy.pdf#page=6) count intervals beginning at running minima of the height. A long progression of $V$ possible lifts contains at most $V^{0.988931}2^{o(m)}$ high starts above the height floor. The high starts covered by any such progression with at least $V^{0.989}$ eligible lifts contribute at most $2^{-0.0000052m+o(m)}$ to $B_m/|S|$.
* [Theorem 6, pages 12–13](output/pdf/sparse-occupancy.pdf#page=12) bounds the loss in the original mean by $2^{-0.0000045m+o(m)}$ when restricting the sixteen-window counts to pairs satisfying the new sparsity, prefix and gap tests. The gap after removing powers of two and three must exceed $N_w^{1.0049}$, where $N_w$ counts all eligible starts of the prefix.
* [Theorem 8 and Corollary 9, pages 16–17](output/pdf/sparse-occupancy.pdf#page=16) require dispersed partners across every sixteen-window selection from the same 65 windows. Removing up to $2^{0.000012m}$ clusters with arbitrary centers per selection costs at most $2^{-0.0000007m+o(m)}$ in the new mean. [Equation (28), page 22](output/pdf/sparse-occupancy.pdf#page=22) gives the remaining sufficient estimate. [Proposition 10](output/pdf/sparse-occupancy.pdf#page=18) shows what can go wrong when the survival and weight tests are relaxed.
* [All six predictions held](output/pdf/sparse-occupancy.pdf#page=21). At $m=36$ the stronger sparsity test retained 61,259,576 of 62,426,977 eligible starts. Of 2,874 compatible high pairs beyond the reduced-gap cutoff, 224 agreed on all four test bits. Fixing each intervening weight predicted 216.83 hits. This finite comparison cannot measure the limiting sixteen-window mean.

Run `make check-sparse-occupancy` for the tables and constants, `make reproduce-sparse-occupancy` for the complete census and independent audit, and `make sparse-occupancy` for the paper.

## Recurrence across sixteen windows

[**Recurrence across sixteen windows** · 25-page PDF](output/pdf/sixteen-windows.pdf) · [Preregistration at 191928a](https://github.com/johnjanik/ATG_Collatz/blob/191928a2f36b105356932cddf6c1c88ba4145229/note/sixteen-windows-preregistration.md) · [LaTeX](note/sixteen-windows.tex) · [Data guide](note/sixteen-windows-data.md) · [Checks](src/check_sixteen_windows.py)

This pursues [Equation (22), page 23 of *Partner-list coverage*](output/pdf/partner-coverage.pdf#page=23). **Exponential decay of $B_m/|S|$ remains open.** A high start outside an exponentially small exception must now sustain one type in 65 windows.

* [Theorems 2 and 9, pages 9 and 18](output/pdf/sixteen-windows.pdf#page=9) bound the union of all three original recurrence populations on long progressions with enough eligible starts. Elsewhere, up to an exponentially small error, all three require an excess of simultaneous integer matches in sixteen intervals.
* [Theorem 4, page 12](output/pdf/sixteen-windows.pdf#page=12) and [Theorem 10 and Corollary 11, pages 19–20](output/pdf/sixteen-windows.pdf#page=19) force at least 195 windows with high odd counts and enough graph partners. Exponentially many other high starts must agree across all 195 on the parity words, chosen positions and types. At least 65 windows have one common type.
* [Theorem 13, pages 22–23](output/pdf/sixteen-windows.pdf#page=22) bounds failures of common partner lists even after repeated deletion. For each retained high start almost every full list on its 65 chosen windows must work for exponentially many other high starts. [Equation (27), page 24](output/pdf/sixteen-windows.pdf#page=24) gives a sufficient estimate on the remaining sparse population using only integer trajectories.
* [Five of six forecasts held](output/pdf/sixteen-windows.pdf#page=5). The local study followed 295,979 starts across 24 two-query windows. At $m=80$ there were 292 starts with at least sixteen type 1 hits under activity alone. The [exploratory control](data/sixteen-windows/control.csv) preserving activity, prefix, entrance weight and first bit predicts 303.72. Without gates, requiring 1% of a cell as partners instead of $10^{-5}$ removed only 0.64% of the sixteen-window tail. No first state with a qualifying second state cleared the strict majority gate in this restricted study.

Run `make check-sixteen-windows` to check the saved data and numerical bounds, `make reproduce-sixteen-windows` for the full census and independent audit, and `make sixteen-windows` for the paper.

## Partner-list coverage

[**Partner-list coverage** · 25-page PDF](output/pdf/partner-coverage.pdf) · [Preregistration at 8856c61](https://github.com/johnjanik/ATG_Collatz/blob/8856c61aa6b49c25cb992acab1e7f2dd263d2453/note/partner-coverage-preregistration.md) · [LaTeX](note/partner-coverage.tex) · [Data guide](note/partner-coverage-data.md) · [Checks](src/check_partner_coverage.py)

One of the four populations in [Equation (20), page 17](output/pdf/ten-histories.pdf#page=17) is exponentially small. **Exponential decay of $B_m/|S|$ remains open.**

* [Theorem 2, page 10](output/pdf/partner-coverage.pdf#page=10) gives $U_2/|S|\le 2^{-1.5\cdot10^{-11}m+o(m)}$ without a high cutoff. The positive gaps available deep in a window are too few to sustain repeated failures of the individual weight floor, except on an exponentially small set.
* [Theorem 6 and Corollary 8, pages 15–21](output/pdf/partner-coverage.pdf#page=15) show why near-complete coverage alone has limited power. In the indicated height range, enough partners at each chosen transition force coverage outside an exponentially small exception, even after repeated deletion. For almost every combined list, the same ten starts must work across up to sixteen chosen windows. The ten may depend on the list.
* [Equation (22), pages 23–24](output/pdf/partner-coverage.pdf#page=23) reduces the high fraction to three smaller populations with error $2^{-8\cdot10^{-8}m+o(m)}$. What remains is to bound how many starts sustain enough persistent partners or enough partners that earlier failed the group balance or negative mean comparison in at least sixteen windows.
* [Five of six forecasts held](output/pdf/partner-coverage.pdf#page=6). The three fresh runs examined 58,720,256 lifts. At $m=96$, 1,480 of 6,818 anchors reached 75% coverage for persistent partners, far above the predicted share below 1%. All were low continuations of one prefix. An [exploratory recount](data/partner-coverage/peeling.csv) requiring those anchors to support each other left at most 403, then zero. The two-prefix, three-query test omits the full graph conditions. None of the observed states cleared the majority gate.

Run `make check-partner-coverage` for the saved data and numerical bounds, `make reproduce-partner-coverage` for the census and independent packing audit, and `make partner-coverage` for the paper.

## Ten fixed Collatz histories

[**Ten fixed Collatz histories** · 18-page PDF](output/pdf/ten-histories.pdf) · [Preregistration at baeea2f](https://github.com/johnjanik/ATG_Collatz/blob/baeea2f4e4762d7e2567c3efa6d43c9619688e82/note/ten-histories-preregistration.md) · [LaTeX](note/ten-histories.tex) · [Data guide](note/ten-histories-data.md) · [Checks](src/check_ten_histories.py)

This follows [Theorem 4, pp. 12–13 of *Changing companions*](output/pdf/companion-switching.pdf#page=12) and its [seven-shell census](experiments/companion-switching/). **Exponential decay of $B_m/|S|$ remains open.** Two successive changes can occur for the same ten high starts in a local arithmetic test. A new counting theorem shows how much more the full graph would have to sustain.

* [Pages 4–7](output/pdf/ten-histories.pdf#page=4) report all five preregistered forecasts, which held at $m=76,80,84$. At 84 the largest simultaneous group with one high final weight had four anchors. In an exploratory extension at 96, 6,026 ordered partner pairs supported ten or more such anchors. The maximum was 17. It fell to six when at least half the partners had to change at both steps, and five when at least half had to have failed an earlier comparison explicitly. These tests use two prefixes and an enlarged three-query window. They omit the full majority, support and graph conditions.
* The [list counts](data/ten96/ten_coverage.csv) distinguish finding one example from covering the possible partners of a start. For the first comparison, 187 of 386 high anchors had at least one pair that worked for nine others of the same weight. Only 62,825 of 410,695,901 anchor–pair incidences did so.
* [Theorem 2, pp. 9–16](output/pdf/ten-histories.pdf#page=10) works on the full graph. Outside an exception of size at most $|S|2^{-0.00006m+o(m)}$ among high starts, for every admissible schedule of $f=\lceil10^{-11}m\rceil$ transitions, at most a fraction $2^{-f}$ of its partner lists fail to extend. Each extending list in the theorem has at least $2^{0.7128m}$ ordered completions by nine other fixed high starts. Signed differences among any five slots recur on at least $2^{0.0296m}$ prefixes, with the other offsets fixed modulo $6^{48}$ and all tests imposed in one family.
* [Equation (20), page 17](output/pdf/ten-histories.pdf#page=17) gives a sufficient bound on the number of starts with this coverage. It includes three possible earlier failures and the separate case of persistent partners.

Run `make check-ten-histories` to check the saved results, `make audit-ten-histories` for the independent single-step audit at 96, `make reproduce-ten-histories` for a fresh comparison of all 24 CSV files and `make ten-histories` for the paper.

## Sparse parity on Collatz histories

[**Sparse parity on Collatz histories** · 27-page PDF](output/pdf/sparse-parity.pdf) · [Preregistration at a1f4c2d](https://github.com/johnjanik/ATG_Collatz/blob/a1f4c2dfcf858ee41450c7b620f4893f269d15fc/note/sparse-parity-preregistration.md) · [LaTeX](note/sparse-parity.tex) · [Data guide and seven tables](note/sparse-parity-data.md) · [Exact checks](src/check_sparse_parity.py) · [Rate certificates](src/sparse_parity_bounds.py)

This pursues [Equation (25) on page 22 of *Johnson spaces and Collatz pairs*](output/pdf/johnson.pdf#page=22). **Exponential decay of $B_m/|S|$ remains open.** A sharper bound on the number of marked endpoints in each parity class lowers the mark penalty from 9 to 1.725. All signs retain the exact middle integer and all starting multiplicities.

* [Theorem 7, page 10](output/pdf/sparse-parity.pdf#page=10) bounds the contribution from histories with fewer than $0.008m$ graph marks in the relevant direction by $0.115^j 2^{-0.000021m+o(m)}$ in absolute value after averaging selectors. The exact exterior exponent $0.003064698329\ldots$ permits a threshold of $0.0105m$. [Corollary 8](output/pdf/sparse-parity.pdf#page=11) bounds high rows with fewer than $0.0137m$ marks even under the original plus rule.
* [Pages 12–15](output/pdf/sparse-parity.pdf#page=12) explain how a reflected tail can defeat the even-degree test. Two families have genuine integer continuations with no high rows and miss the exact middle equality by an exponentially small amount.
* [Pages 16–20](output/pdf/sparse-parity.pdf#page=16) combine sparse degrees using discrete Chebyshev polynomials. The contribution before $0.0065m$ graph marks is exponentially small at any fixed positive degree density through 0.001. [Equation (33), page 27](output/pdf/sparse-parity.pdf#page=27) gives the remaining one-sided estimate, equivalent to decay for a suitable choice of density.
* [Pages 22–26](output/pdf/sparse-parity.pdf#page=22) report all five preregistered forecasts, which held. The complete shells contained 2,444,406 eligible starts. The restricted long designs reached $m=8000$ and saw neither tail. One lift at $m=3000$ reversed a family's signed score. [Theorem 17](output/pdf/sparse-parity.pdf#page=25) explains why small scores on the fair-word scale cannot certify the required rate.

Run `make check-sparse-parity` to verify the tables and bounds, `make reproduce-sparse-parity` to regenerate them with GMP and `make sparse-parity` for the paper.

## Johnson spaces and Collatz pairs

[**Johnson spaces and Collatz pairs** · 23-page PDF](output/pdf/johnson.pdf) · [Preregistration at 907c16c](https://github.com/johnjanik/ATG_Collatz/blob/907c16c32b565596e75f0b62ff395de3ded7096e/note/johnson-preregistration.md) · [LaTeX](note/johnson.tex) · [Data and certificates](note/johnson-data.md) · [Exact checks](src/check_johnson.py)

This investigates [Equation (22) on page 18 of *Signed drift after the mark threshold*](output/pdf/post-mark.pdf#page=18). **Exponential decay of $B_m/|S|$ remains open.** The Johnson spectrum gives a sharper distance test and shows why fixed window weights alone cannot establish the required saving.

* [Theorems 3–5, pages 7–9](output/pdf/johnson.pdf#page=7) identify a constant spectral contribution with limiting exponent $0.002367782887\ldots$, above the target $0.002366768269\ldots$. In a homogeneous model of distinct words, even the minimum over the distance-restricted linear program has this higher rate.
* [Theorems 6–10, pages 10–14](output/pdf/johnson.pdf#page=10) give a simultaneous upper-tail estimate. [Equation (16), page 13](output/pdf/johnson.pdf#page=13) preserves the strict-saving question with the upper Hamming distance fraction reduced from 0.464 to $0.433977943+o(1)$. The same integer pairs must pass every original test. The lower spectral degrees give an equivalent test on the full groups.
* [Pages 15–20](output/pdf/johnson.pdf#page=15) bound the cost of local congruences, report the census, and test what happens when exact equality and graph eligibility are relaxed. [Theorem 15, page 22](output/pdf/johnson.pdf#page=22) gives another sufficient condition using a signed average over sparse sets of positions on all eligible starts.

All five preregistered forecasts held. The study includes 56 rational LP certificates and six complete shells with 763,364 eligible starts. The census uses two windows and omits graph eligibility. Run `make check-johnson` for verification, `make reproduce-johnson` for regeneration and `make johnson` for the paper.

## Signed drift after the mark threshold

[**Signed drift after the mark threshold** · 24-page PDF](output/pdf/post-mark.pdf) · [Preregistration at 5264a57](https://github.com/johnjanik/ATG_Collatz/blob/5264a5780ca6d14bf9d981a6486da53a5c2d6c34/note/post-mark-preregistration.md) · [LaTeX](note/post-mark.tex) · [Data guide and seven tables](note/post-mark-data.md) · [Checks](src/check_post_mark.py) · [Rate certificates](src/post_mark_bounds.py)

This follows the [signed drift estimate on page 7 of the review](output/pdf/paths-review.pdf#page=7). **Exponential decay of $B_m/|S|$ remains open.** Every vote uses only earlier marks for entry. All surviving pairs retain their actual middle and terminal integers.

* [Pages 3–6](output/pdf/post-mark.pdf#page=3) derive a crossing rule for individual histories and report all five preregistered forecasts. Four held. At $m=22,24,26$ repeated second halves from different starts added only 2.6–3.8% to the self-pair count. The 172,032 longer draws test a prescribed weight slice and the crossing rule. They cannot measure recurrence in the full graph.
* [Theorems 4 and 7, pages 8–10](output/pdf/post-mark.pdf#page=8) bound how many starts can come close at an active query. The exponent in Proposition 1 for $D_\sigma^2/|\Omega_\sigma|$ falls from $0.72615824\ldots$ to $0.689819$, and to $0.642394$ when the first continuation half has weight below $\theta m$.
* [Theorem 16 and Equation (22), page 18](output/pdf/post-mark.pdf#page=18) give a sufficient estimate on pairs with shared earlier marks, intermediate Hamming distance and separated integer trajectories. [Theorem 17, pages 20–23](output/pdf/post-mark.pdf#page=20) constructs exponentially many false matches under a relaxation of the exact middle quotient.

Use `make check-post-mark` to verify the results, `make reproduce-post-mark` to regenerate the tables and `make post-mark` to build the paper.

## Claude’s critique and the response

[Critique and response](note/paths-exchange.md) · [Claude’s proposal](output/pdf/paths.pdf) · [Technical response and proofs](output/pdf/paths-review.pdf) · [Consolidated report](output/pdf/continuation-status.pdf) · [Checks](src/check_paths_review.py)

The response examines how to select votes using earlier marks and when a bound on middle-quotient multiplicities would imply exponential decay. The signed drift after the mark threshold remains open.

## Recurring multiplicity deficits

[**Recurring multiplicity deficits** · 30-page PDF](output/pdf/recurring-deficits.pdf) · [Initial preregistration](https://github.com/johnjanik/ATG_Collatz/blob/3042e141e4547f9faa05c472497b5507e7a43537/note/recurring-deficits-preregistration.md) · [Prospective validation](https://github.com/johnjanik/ATG_Collatz/blob/1e9ee5e05d908ce039de542e54a3d72127b40560/note/recurring-deficits-validation.md) · [LaTeX](note/recurring-deficits.tex) · [Data guide and 20 tables](note/recurring-deficits-data.md) · [Checks](src/check_recurring_deficits.py)

This follows [Equation (30), p. 25 of *Multiplicities at translated gaps*](output/pdf/translated-gaps.pdf#page=25). **Exponential decay of $B_m/|S|$ remains open.** Repeated deficits occur in the sampled arithmetic classes even after controlling for the available lift pairs. The new proof bounds how long a gap or shift can recur and shows what a single high start must do when its companions change.

* [Pages 5–10](output/pdf/recurring-deficits.pdf#page=5) report all five initial forecasts and three fresh validation forecasts. All held. In one class at $m=60$, the simultaneous bounds identify 374 gaps carrying at least 4.6967% of its distinct-lift weight, under independent uniform prefix draws. Shift $+9720$ passes at 281 gaps, with 48 also passing after adjustment. These are sampled finite results.
* [Pages 11–17](output/pdf/recurring-deficits.pdf#page=11) reduce a complete window of phase constraints to one rotation and count the available lift pairs. The new matching preserves both valuations, the unit modulo a growing power of six, and nearly equal geometric availability. [Proposition 1](output/pdf/recurring-deficits.pdf#page=7) separately bounds the charge for the original ranks after allowing compensating surpluses.
* [Theorems 9–10, pp. 21–23](output/pdf/recurring-deficits.pdf#page=21) show that outside a fraction $2^{-0.0000015m+o(m)}$ of $S$, each high start must itself supply many qualifying pairs at least $0.0015m$ times. One window contains exponentially many companions sharing all earlier answers, phase bins and mark decisions.
* [Theorems 12–13, pp. 26–28](output/pdf/recurring-deficits.pdf#page=26) bound the reuse of any fixed high-precision shift and give an exponential estimate for nearly continuous returns of the same gap under a height condition. [Equation (35), p. 29](output/pdf/recurring-deficits.pdf#page=29) asks for an exponential bound when both gaps and companions can vary.

Use `make check-recurring-deficits` to verify the results, `make reproduce-recurring-deficits` for fresh runs at the saved seeds and `make recurring-deficits` to build the paper.

## Multiplicities at translated gaps

[**Multiplicities at translated gaps** · 27-page PDF](output/pdf/translated-gaps.pdf) · [Preregistration at 710c902](https://github.com/johnjanik/ATG_Collatz/blob/710c902f4cbb942afb261ebb104256ab9fb81958/note/translated-gaps-preregistration.md) · [LaTeX](note/translated-gaps.tex) · [Data guide and tables](note/translated-gaps-data.md) · [Checks](src/check_translated_gaps.py)

This investigates [Equation (27) on p. 20 of *Signed differences in sparse prefixes*](output/pdf/sparse-siblings.pdf#page=20). **Exponential decay of $B_m/|S|$ remains open.** A single subexponential shift cannot give exponentially small relative mismatch in total variation. Ordering candidate gaps by phase makes the cost of missing arithmetic partners exponentially small. Unequal counts of genuine histories can still leave positive excess.

* [Pages 5–7](output/pdf/translated-gaps.pdf#page=5) report five successful preregistered comparisons across 316 time slices. At 38 the first common shift matched 70.37% of distinct-lift weight. All admissible shifts together matched 99.21%. No gap passed both original cutoffs on the registered shells. The [larger probes on p. 26](output/pdf/translated-gaps.pdf#page=26) cover only the first four positions at 40 and 42.
* [Theorems 2–8, pp. 9–16](output/pdf/translated-gaps.pdf#page=9) bound the single-shift mismatch, characterize optimal matching and compare the actual weights across $2^{0.04m+O(1)}$ alternative ranks. The loss from a lack of arithmetic candidates is at most $2^{-0.00196m+o(m)}$.
* [Theorem 9, pp. 17–19](output/pdf/translated-gaps.pdf#page=17) permits a signed excess of 0.56% in each class before summing the positive parts. At 38, the excess above this allowance was 0.314% of all off-diagonal weight. It was highest in the last block.
* [Theorem 10 through Corollary 13, pp. 20–24](output/pdf/translated-gaps.pdf#page=20) force simultaneous multiplicity deficits for many common shifts if exponential decay fails. The comparisons can preserve the exact binary and ternary gap valuations and the unit modulo a growing power of six. [Equations (30)–(31), p. 25](output/pdf/translated-gaps.pdf#page=25) isolate a sufficient bound on the weight of these deficits.

Run `make check-translated-gaps` for verification, `make reproduce-translated-gaps` to repeat the complete scans and the larger probes, or `make translated-gaps` to build the paper.

## Signed differences in sparse prefixes

[**Signed differences in sparse prefixes** · 21-page PDF](output/pdf/sparse-siblings.pdf) · [Preregistration at be5bd8a](https://github.com/johnjanik/ATG_Collatz/blob/be5bd8aefa642f367aa3062fdafd6d0d6ebb6be8/note/sparse-siblings-preregistration.md) · [LaTeX](note/sparse-siblings.tex) · [Data guide and twelve tables](note/sparse-siblings-data.md) · [Checks](src/check_sparse_siblings.py)

This follows [Corollaries 10–11 of *Repeated parity imbalances*](output/pdf/parity-splits.pdf#page=19). Each integer start retains its vote even when several paths reach the same state. **Unrestricted exponential decay of $B_m/|S|$ remains open.**

* [Pages 4–5](output/pdf/sparse-siblings.pdf#page=4) report all five preregistered comparisons. All held. At $m=38$ there were 213,955,262 starts in $S$. The sum of squared local differences divided by visits was 0.995725. The signed contribution across prefixes was $-0.673\%$ of that sum, with much larger swings by block.
* [Theorem 2 and Proposition 3, pp. 7–10](output/pdf/sparse-siblings.pdf#page=7) give exponential control inside prefixes of length $\lfloor3m/4\rfloor$ retaining a fraction at least $2^{-0.00003m}$ of their lifts. An explicit sparse family qualifies. The covered prefixes together have exponentially small share of $S$.
* [Theorems 7–8 and Corollary 9, pp. 13–16](output/pdf/sparse-siblings.pdf#page=13) determine the pair sign from the lift gap and bound the weight of every gap. If decay fails, along a subsequence at one common position, depth and entrance weight, at least $2^{0.07196m-o(m)}$ distinct positive-sign gaps must each recur in more than $2^{0.534m}$ prefixes, using 32 pieces per block.
* [Theorem 11 and the experiments, pp. 17–19](output/pdf/sparse-siblings.pdf#page=17) give one sign-reversing translation for each weight and test more flexible matching. The coarser four-piece experiment confirmed the sign on 669,435,147 ordered incidences. [Equation (27), p. 20](output/pdf/sparse-siblings.pdf#page=20) asks how much excess weight can remain on the positive sign after the proven removals.

Run `make check-sparse-siblings` to verify the results, `make reproduce-sparse-siblings` for the complete census or `make sparse-siblings` to build the paper.

## Repeated parity imbalances

[**Repeated parity imbalances** · 22-page PDF](output/pdf/parity-splits.pdf) · [Preregistration at d954dee](https://github.com/johnjanik/ATG_Collatz/blob/d954deefceba621c726cc469586edd52072a9b18/note/parity-splits-preregistration.md) · [LaTeX](note/parity-splits.tex) · [Data guide and eight tables](note/parity-splits-data.md) · [Checks](src/check_parity_splits.py)

This follows [Equation (21), p. 19 of *Exceptional matching words*](output/pdf/exceptional.pdf#page=19). **Exponential decay of $B_m/|S|$ remains open.** Except for an exponentially small fraction of $S$, every high start must encounter repeated odd majorities in both reading orders of the same block. A third order chooses the unread bit with the fewest odd votes at each parent.

* [Pages 3–6](output/pdf/parity-splits.pdf#page=3) give all five preregistered outcomes. Three held. In the original blocks $Q_{26}=2689/166513$ and every even shell from 28 through 42 gave zero. In separate 26-bit windows at 40, two marks per direction occurred on 24.36% and 39.18% of eligible starts. Both counts fell to zero when stopping after 17 queries.
* [Theorems 3 and 5, pp. 9–12](output/pdf/parity-splits.pdf#page=9) bound $Q_m$ and $B_m/|S|$ using positive differences of actual child counts on common paths. For the high set a growth exponent below 0.00115 for the three-order score suffices. [Theorems 6–7](output/pdf/parity-splits.pdf#page=14) also impose a heavy third of the same block and simultaneous support by distant input and output integers.
* [Theorem 8 and Proposition 9, pp. 16–18](output/pdf/parity-splits.pdf#page=16) give exponential decay conditional on dense early prefixes and show that these prefixes cover an exponentially small share of $S$.
* [Corollaries 10–11, pp. 19–20](output/pdf/parity-splits.pdf#page=19) reduce the problem to signed pair counts. Using both ends permits a test at depths through $0.12m+O(1)$, with allowed growth exponent strictly below 0.67250928. [Page 21](output/pdf/parity-splits.pdf#page=21) lists the open bounds.

Run `make check-parity-splits` for verification, `make reproduce-parity-splits` to repeat the complete census or `make parity-splits` to build the paper.

## Exceptional matching words

[**Exceptional matching words** · 21-page PDF](output/pdf/exceptional.pdf) · [Preregistration at ae07015](https://github.com/johnjanik/ATG_Collatz/blob/ae07015b6ef150e0f2064942c204406f77b9c42e/note/exceptional-preregistration.md) · [LaTeX](note/exceptional.tex) · [Data guide and eleven tables](note/exceptional-data.md) · [Checks](src/check_exceptional.py)

This follows [Equation (27), p. 26 of *Intermediate agreement in Collatz histories*](output/pdf/intermediate.pdf#page=26). **Exponential decay of $B_m/|S|$ remains open.** A spectral bound tests whether starts in a matching word can support each other. A second argument bounds the aggregate mass of assigned words lacking a persistent bias in the actual conditional parity counts.

* [Pages 4–6](output/pdf/exceptional.pdf#page=4) report all five preregistered predictions. Four held. At $m=33$ the largest five-list mean was lower than predicted. The pair census covered 333,529,838,180 ordered matching incidences. The separate projection census reached 1,246,855,525 starts in $S$ at 41.
* [Theorem 1, pp. 7–8](output/pdf/exceptional.pdf#page=7) and an independent direct enumeration exclude every nonempty internally surviving subset in all 3,328 block words at $m=25,27,31$. The old upper sums each exceed 3.56. The finite exclusions are compatible with nonempty high sets.
* [Theorem 3 and Lemma 4, pp. 9–12](output/pdf/exceptional.pdf#page=9) bound the population failing either conditional drift or local density at some integer scale. [Theorem 5, pp. 13–16](output/pdf/exceptional.pdf#page=13) retains a common set of high starts through many simultaneous arithmetic tests, with loss at most $|S|2^{-0.00117m+o(m)}$.
* [Equations (19)–(21), pp. 18–20](output/pdf/exceptional.pdf#page=18) give two sufficient targets. The first counts words with persistent bias and enough internally compatible partners. The second counts starts whose block visits splits with more than 52% odd inputs on at least 4% of levels in each reading direction. No such split appeared on the six tested shells from 31 through 41. The error bound is still vacuous at those lengths.

Run `make check-exceptional` for verification, `make reproduce-exceptional` to repeat the complete scans, or `make exceptional` to build the paper.

## Intermediate agreement in Collatz histories

[**Intermediate agreement in Collatz histories** · 29-page PDF](output/pdf/intermediate.pdf) · [Preregistration at 32f1336](https://github.com/johnjanik/ATG_Collatz/blob/32f1336a0171132f97297a16c89a9eb2c65676e8/note/intermediate-preregistration.md) · [LaTeX](note/intermediate.tex) · [Data guide and seven tables](note/intermediate-data.md) · [Checks](src/check_intermediate.py)

This follows [Equation (27), p. 29 of *Which high-weight histories recur?*](output/pdf/address-population.pdf#page=29). **Exponential decay of $B_m/|S|$ remains open.** It now suffices to bound weighted pairs agreeing on $0.256m\le A<0.745m$ whole letters outside a shared parity block. The allowed growth exponent increases from $0.00387434\ldots$ to $0.004729$.

* [Pages 3–7](output/pdf/intermediate.pdf#page=3) report all five preregistered predictions. All held at $m=29,30,32$. Across the 24 blocks the largest original normalized count was $0.714740$. At 32 the last-block excess over uniform letters fell from $6.68\%$ to $0.0194\%$ after conditioning the two prefixes on remaining eligible. Both comparisons fix the observed number of distant matches.
* [Theorem 3, pp. 11–14](output/pdf/intermediate.pdf#page=11) proves the part with $A\ge0.788m$ is at most $2^{-0.00137m+o(m)}$. The bound for the full count is still too large. [Theorem 6, pp. 15–21](output/pdf/intermediate.pdf#page=15) proves the narrower sufficient condition by weighting the selected lists and bounding their entropy.
* [Theorem 10 and Corollary 11, pp. 22–24](output/pdf/intermediate.pdf#page=22) bound the loss from repeated deletion by $|S|2^{-0.00313428m+o(m)}$ at the stated threshold. Each remaining start has at least $2^{0.45550m}$ partners in one block for large $m$. They must be distant from it at both the input and the exact terminal integer.
* [Theorem 12, pp. 25–27](output/pdf/intermediate.pdf#page=25) bounds the eligible population in each matching word before deletion. The exploratory calculation rules out even a first-round survivor in all eight blocks at $m=38,40$. This is a finite degree test. The asymptotic error in the deletion bound can still cover the whole high set at these lengths. [Page 28](output/pdf/intermediate.pdf#page=28) identifies the remaining joint test and an equivalent question on high starts.

Run `make check-intermediate` to check the results, `make reproduce-intermediate` for both complete scans or `make intermediate` to build the paper.

## Which high-weight histories recur?

[**Which high-weight histories recur?** · 30-page PDF](output/pdf/address-population.pdf) · [Preregistration at 7240a87](https://github.com/johnjanik/ATG_Collatz/blob/7240a87653c99fc04efd8eee14b37c145bfca1ac/note/address-population-preregistration.md) · [LaTeX](note/address-population.tex) · [Data guide and nine tables](note/address-population-data.md) · [Checks](src/check_address_population.py)

This follows [Corollary 3, pp. 15–16 of *How many addresses can coexist?*](output/pdf/address-packing.pdf#page=15). **Exponential decay of $B_m/|S|$ remains open.** We bound the part that lacks distant partners, then show how often the same partners must recur if the high population is large.

* [Pages 4–9](output/pdf/address-population.pdf#page=4) report all six preregistered comparisons on seven complete shells through $m=40$. All held, including one that follows from entropy alone. At 40 the high set contains 104,718,612 of 666,360,823 eligible starts. A necessary test with three addresses, a common selection and letter histogram leaves 111 start–selection pairs. None has a compatible second suffix. This test uses reduced labels.
* [Theorem 2, pp. 11–16](output/pdf/address-population.pdf#page=11) bounds the population lacking distant partners by $|S|2^{-0.00138m+o(m)}$ for each fixed selection. The argument controls deep drops by the time still available to recover. [Theorem 6, pp. 18–19](output/pdf/address-population.pdf#page=18) preserves the original four-row tests under repeated removal.
* [Theorem 8, pp. 22–24](output/pdf/address-population.pdf#page=22) finds one common population across selections. If exponential decay fails, then along a subsequence that population has size $|S|2^{-o(m)}$. Each member has at least $|S|2^{-0.33612m}$ distant partners in one block. Each such pair shares a list on at least $2^{0.1988m}$ selections where both rows belong to qualifying families. The families may differ.
* [Theorem 9 and Proposition 10, pp. 25–29](output/pdf/address-population.pdf#page=25) reduce a sufficient estimate to weighted distant pairs agreeing on $0.237m\le A<0.8m$ whole letters outside their matching block. The larger-agreement contribution is exponentially small. A separate exploratory census at $m=20,24,28$ finds all 24 normalized weights below 0.734. [Equation (27), p. 29](output/pdf/address-population.pdf#page=29) states the missing asymptotic bound.

Run `make reproduce-address-population` for the full census and verification, `make check-address-population` to check the published results or `make address-population` to build the paper.

## How many addresses can coexist?

[**How many addresses can coexist?** · 17-page PDF](output/pdf/address-packing.pdf) · [LaTeX](note/address-packing.tex) · [Rational checks](src/check_address_packing.py) · [Figure](src/plot_address_packing.py)

This note follows [Equation (25), p. 31 of *Two earlier cuts*](output/pdf/sync-pasts.pdf#page=31). Each row joins its surviving prefix to its own reverse history at the exact integer quotient. The four comparisons use one selection, one selected list, a common joint table in each window and unequal terminal integers across sides.

* [Theorem 1, pp. 4–12](output/pdf/address-packing.pdf#page=4) proves that **every sufficiently large high-weight class forces exponential coexistence**. If $V\subset H$ has $|V|\ge |S|2^{-0.0001m}$, then for a typical selection and list, one table sequence works for at least $2^{0.3164m-o(m)}$ ordered suffix pairs. Within each such pair, every retained triple has at least $2^{0.00294123m-o(m)}$ distinct earlier addresses for the missing row. The general version needs only $\log_2|V|\ge0.79125m-o(m)$ and gives smaller rates.
* [Theorem 2, pp. 13–14](output/pdf/address-packing.pdf#page=13) constructs genuine examples for every sufficiently large length with at least $2^{0.00193m-o(m)}$ addresses per retained triple. Their continuation weight is $m+o(m)$, outside the event counted by $B_m$. The guaranteed lower agreement is $0.2875-o(1)$.
* [Corollary 3, pp. 15–16](output/pdf/address-packing.pdf#page=15) counts distinct combinations of class, selected list, suffix and address among starts participating in such families in $H$. Exponential decay of this averaged count relative to $|S|$ is equivalent to exponential decay of $B_m/|S|$. **Both decay and the existence of qualifying high-weight classes at unbounded lengths remain open.**

Run `make check-address-packing` to verify the constants and `make address-packing` to build the paper.

## Two earlier cuts

[**Two earlier cuts** · 32-page PDF](output/pdf/sync-pasts.pdf) · [Preregistration at 45a128f](https://github.com/johnjanik/ATG_Collatz/blob/45a128fd9db9804d53159f2b42aac42b7e7fc6bb/note/sync-pasts-preregistration.md) · [LaTeX](note/sync-pasts.tex) · [Data guide and five tables](note/sync-data.md)

This study follows [Equation (23), p. 27 of *Which entrances have a past?*](output/pdf/entrance-pasts.pdf#page=27). **Exponential decay of $B_m/|S|$ remains open.** The new bound limits how many genuine starts can share a suffix and two earlier ternary residues. It keeps the terminal integer throughout.

* [Pages 6–10](output/pdf/sync-pasts.pdf#page=6) report all five preregistered comparisons. All five predictions held. In the partial reverse search at modulus six, one consistent path per row gave 36,786,568 incidences against 160,944,688 from combining the cuts separately. Deleting combinations without a second choice in every coordinate left 735,576 at modulus six and zero at 36. In the separate genuine census at $m=37,38$, none of 940,464 ordered combinations with common entrance weight matched both earlier weights and residues modulo six. These are finite necessary tests.
* [Theorem 4 and Corollary 5, pp. 11–16](output/pdf/sync-pasts.pdf#page=11) bound multiplicity with several simultaneous arithmetic conditions. Two earlier residues at specified depths together with the suffix leave at most $2^{o(m)}$ genuine starts for fixed weights. [Page 17](output/pdf/sync-pasts.pdf#page=17) checks those depths on genuine pairs.
* [Theorem 7 and Corollaries 8–9, pp. 19–21](output/pdf/sync-pasts.pdf#page=19) give a deletion criterion counting distinct earlier addresses. Failure of decay forces exponentially many addresses for every retained triple. [Theorem 10, p. 22](output/pdf/sync-pasts.pdf#page=22) also forces a large set of alternatives separated on every sufficiently informative collection of a bounded number of earlier parity intervals.
* [Theorem 11, pp. 24–29](output/pdf/sync-pasts.pdf#page=24) constructs large families when integer matching is relaxed at one cut. [Pages 30–31](output/pdf/sync-pasts.pdf#page=30) rule out that construction for genuine large classes and locate the remaining count.

[Reverse scan](src/sync_pasts.cpp) · [Forecasts and genuine starts](src/sync_pasts.py) · [Independent checks](src/check_sync_pasts.py) · [Trit depths](src/sync_depths.py) · [Parity windows](src/sync_windows.py) · [Figures](src/plot_sync_pasts.py)

Run `make reproduce-sync-pasts` to regenerate and check all five tables, `make check-sync-pasts` for verification only and `make sync-pasts` to build the paper.

## Which entrances have a past?

[**Which entrances have a past?** · 28-page PDF](output/pdf/entrance-pasts.pdf) · [Pre-registration at beeb263](https://github.com/johnjanik/ATG_Collatz/blob/beeb263eee4d732ea1080a304f66bfb7b0c3e407/note/entrances-preregistration.md) · [LaTeX](note/entrance-pasts.tex) · [Data guide and all 16 tables](note/entrance-data.md) · [Checks](src/check_entrance_pasts.py)

**224 of 44,230,246,739,264** candidate combinations of four distinct entrances and one selection were realized in the preregistered pool. This necessary test keeps the two suffix agreements and the exact terminal integers. The stricter common-table test has an empty denominator at the minimum weight. The study follows [Equation (24), p. 24 of *Four histories at the same selection*](output/pdf/quotient-rectangles.pdf#page=24).

* [Pages 6–10](output/pdf/entrance-pasts.pdf#page=6) compare the four preregistered predictions with the results. At $18\le m\le23$ there are only 21 distinct unordered pairs of sides behind those 224 combinations. The fixed-size prediction is 385.31. Resolving half of the reverse odd steps changes it to 383.18.
* [Pages 11–13](output/pdf/entrance-pasts.pdf#page=11) extend the genuine census to $m=37,38$. All six full-table examples by starts have only two distinct entrances. Theorem 3 proves the gap of four for equal-weight mergers through time 50 and certifies the first possible merger at time 34.
* [Pages 14–17](output/pdf/entrance-pasts.pdf#page=14) give a separate exploratory experiment at higher weights. All 280 full-table combinations fail the very first reverse odd step. They arise from four middle configurations. Theorem 6 proves that, in the relevant height range, existence of a reverse path through the first $0.23075m-O(1)$ odd steps is equivalent to being prime to three. This test omits earlier synchronization labels.
* [Theorems 7–8, pp. 18–21](output/pdf/entrance-pasts.pdf#page=18) bound simultaneous occupation using real intervals and both binary and ternary residues. They give exponential savings under an explicit lower bound on the number of candidate quadruples in a product of boxes.
* [Theorem 10 and Corollaries 11–12, pp. 24–27](output/pdf/entrance-pasts.pdf#page=24) show that failure of exponential decay would require a single family with exponentially many possible fourth rows at every retained triple. [Equation (23), p. 27](output/pdf/entrance-pasts.pdf#page=27) gives a sufficient test for eliminating such families. **Exponential decay of $B_m/|S|$ remains open.**

[Entrance scanner](src/entrance_pasts.cpp) · [Forecasts and simulations](src/entrance_pasts.py) · [New shells](src/entrance_shells.py) · [Merger search](src/entrance_mergers.cpp) · [Reverse block costs](src/entrance_plateau.cpp) · [Figures](src/plot_entrance_pasts.py)

Run `make check-entrance-pasts` to verify the results, `make reproduce-entrance-pasts` to repeat all enumerations and `make entrance-pasts` to build the paper.

## Four histories at the same selection

[**Four histories at the same selection** · 25-page PDF](output/pdf/quotient-rectangles.pdf) · [LaTeX](note/quotient-rectangles.tex) · [Integer scanner](src/quotient_rectangles.cpp) · [Tables](src/quotient_rectangles.py) · [Checks](src/check_quotient_rectangles.py) · [Figure](src/plot_quotient_rectangles.py)

**Exponential decay of $B_m/|S|$ remains open.** This paper pursues [Equation (26), p. 26 of *Which pasts reach the middle?*](output/pdf/middle-trits.pdf#page=26). All four cross pairs keep their exact integer histories and use a single selection of positions. Write $F=N^4 2^{-3rDm-2\ell}$ for the comparison scale in that equation.

* [Theorem 3, pp. 4–6](output/pdf/quotient-rectangles.pdf#page=4) bounds the original weighted contribution by $F2^{-0.0061m}$ when the four starts satisfy two independent small linear relations. The common suffix on each side gives an integer shift with two exact descriptions, one at the entrance and one at the middle.
* [Theorems 4 and 6, pp. 7–16](output/pdf/quotient-rectangles.pdf#page=7) cap the contribution using the sizes of the selected groups. A single small relation now gives an exponential saving. If decay fails, a large contribution must survive simultaneous quadratic tests on states and quotients at different times. The proof allows mergers within either side.
* [Theorem 11, p. 17](output/pdf/quotient-rectangles.pdf#page=17) bounds the capped weight failing a second quadratic test by $F2^{-0.0006m}$. In particular one can compare the two entrance quotients with the opposite terminal integers.
* [Proposition 12, pp. 18–20](output/pdf/quotient-rectangles.pdf#page=18) replaces the orbit up to the suffix entrance by a bounded real error. This permits a family of $\lfloor 2^{0.795m}\rfloor$ rows with genuine subsequent orbits whose original rectangle count exceeds its own comparison scale exponentially.
* [Pages 21–23](output/pdf/quotient-rectangles.pdf#page=21) report complete shell counts for $10\le m\le36$ with coarser labels. At the required suffix length 427,568 ordered quadruple and selection combinations pass the common positions and terminal tests. Of these 128 pass two further comparisons and none has the same full table at all four corners.
* [Equation (24), p. 24](output/pdf/quotient-rectangles.pdf#page=24) gives the remaining sufficient bound. It concerns the simultaneous realization of the four suffix entrances by surviving earlier orbits.

[Counts by suffix length](data/quotient_rectangles.csv) · [Candidate sides](data/quotient_rectangle_sides.csv)

Run `make check-quotient-rectangles` for verification, `make reproduce-quotient-rectangles` for the full enumeration and `make quotient-rectangles` for the paper.

## Which pasts reach the middle?

[**Which pasts reach the middle?** · 27-page PDF](output/pdf/middle-trits.pdf) · [LaTeX](note/middle-trits.tex) · [Integer scanner](src/middle_trits.cpp) · [Tables](src/middle_trits.py) · [Checks](src/check_middle_trits.py) · [Figures](src/plot_middle_trits.py)

**Exponential decay of $B_m/|S|$ remains open.** The paper follows [Equation (23) of One pair across many selections](output/pdf/joint-selections.pdf#page=23). Each continuation enters with the count of surviving pasts reaching its exact middle integer. Pair tests keep both terminal integers and require them to differ.

* [Theorem 5, pp. 4–8](output/pdf/middle-trits.pdf#page=4) proves an exponential saving for the genuine pairs whose cumulative gain from resolving ternary digits stays below the stated threshold. The averaged estimate has an extra $0.0053m$ bits of saving in one of three intervals. Controlling the gain for all the other pairs is still necessary for this route.
* [Theorem 11 and Corollary 12, pp. 14–19](output/pdf/middle-trits.pdf#page=14) show what failure would require. On a subsequence, a single joint table must draw on at least $2^{0.4838m}$ different ordered pairs of past suffixes of length $\lfloor 0.75m\rfloor$ for each retained selection.
* [Theorem 14, p. 21](output/pdf/middle-trits.pdf#page=21) requires four distinct starts arranged in a rectangle. On each side the two starts share their last $\lfloor 0.69m\rfloor$ past bits. All four cross pairs must pass the same selection and joint table. [Equations (25) and (26), p. 26](output/pdf/middle-trits.pdf#page=26) give two alternative sufficient estimates.
* [Pages 22–25](output/pdf/middle-trits.pdf#page=22) cover 939,146,548 candidate middle integers counted with their weight labels. In the one-window experiment through $m=24$ there were 10,210,330 ordered pair and selection combinations. No two disjoint pairs met even the two suffix conditions at the same weight, table and selection. The experiment uses reduced labels and gives no asymptotic bound.

[Shell totals](data/middle_trits_shells.csv) · [Ternary levels](data/middle_trits_levels.csv) · [Successful joint tables](data/middle_trits_pairs.csv) · [All tables pooled](data/middle_trits_pooled.csv) · [Suffix repetitions](data/middle_trits_suffixes.csv)

Run `make check-middle-trits` for verification, `make reproduce-middle-trits` for the full enumeration and `make middle-trits` for the paper.

## One pair across many selections

[**One pair across many selections** · 24-page PDF](output/pdf/joint-selections.pdf) · [LaTeX](note/joint-selections.tex) · [Integer enumeration](src/joint_selections.cpp) · [Tables](src/joint_selections.py) · [Checks](src/check_joint_selections.py) · [Figures](src/plot_joint_selections.py)

**Exponential decay of $B_m/|S|$ remains open.** Starting from [Equation (16) of the preceding paper](output/pdf/conditional-h.pdf#page=15), the new argument counts how often the same two integer histories pass overlapping selections. It fixes the middle quotient of each start and excludes equal final integers.

* [Theorem 5 and Corollary 8, pp. 7–10](output/pdf/joint-selections.pdf#page=7) show what failure would force along a subsequence. Almost every union of five disjoint selections of $b=\lceil m/20\rceil$ positions would have at least $|S|^2 2^{-0.494466m}$ ordered pairs matching on the entire union. The result extends to unions covering 27.9% of the positions. Different unions may have different pairs.
* [Theorem 9 and Corollary 11, pp. 11–17](output/pdf/joint-selections.pdf#page=11) give a bound for prescribed words on a fixed number of separated intervals and apply it to mismatch counts inside the same selected cells.
* [Pages 18–19](output/pdf/joint-selections.pdf#page=18) charge each pair for the actual number of selections its letter counts permit. [Pages 22–23](output/pdf/joint-selections.pdf#page=22) quantify the gap for a fixed-weight comparison and state the remaining sufficient estimate in Equation (23).
* [Pages 20–21](output/pdf/joint-selections.pdf#page=20) compare all 561 starting selections at $m=34$. The finite experiment uses smaller moduli and four cuts. Its tables count unordered pairs of distinct starts and record equal terminal values separately.

[Shell totals](data/joint_selections_shells.csv) · [Agreement histograms](data/joint_selections_hist.csv) · [All union sizes](data/joint_selections_unions.csv) · [Extensions of each starting selection](data/joint_selections_bases.csv)

Run `make check-joint-selections` for verification, `make reproduce-joint-selections` for full enumeration and `make joint-selections` for the manuscript.

## The conditional law in H

[**The conditional law in H** · 16-page PDF](output/pdf/conditional-h.pdf) · [LaTeX](note/conditional-h.tex) · [Computation](src/conditional_h.py) · [Independent checks](src/check_conditional_h.py) · [Figure](src/plot_conditional_h.py)

**At $m=126$ there are no distinct eligible starts with full synchronization modulo $6^{48}$.** Equal odd counts through step 252 and common residues at times 0 and 252 already exclude every distinct pair, even modulo $6^{31}$. The conditional cost on this empty event is undefined. [Pages 9–11](output/pdf/conditional-h.pdf#page=9) give an integer certificate and extend the exclusion through $m=198$ for fixed exponent 48 and through $m=270$ for the scheduled exponent $\lfloor(\log_2 m)^2\rfloor$.

* [Pages 3–5](output/pdf/conditional-h.pdf#page=3) give the exact law with window weights and boundary residues. A continuation is weighted by the number of eligible pasts reaching its exact middle quotient. The same formula retains the final integer in every pair test.
* [Pages 6–7](output/pdf/conditional-h.pdf#page=6) exhibit a counterexample to independent sampling of the windows and compare joint mismatch counts in complete shells through $m=26$. [Page 8](output/pdf/conditional-h.pdf#page=8) proves the sharp local threshold of $2e+1$ steps for a window of fixed weight and boundary residues modulo $6^e$.
* [Pages 12–15](output/pdf/conditional-h.pdf#page=12) bound the contribution of specified mismatch patterns on the same pair. The aggregate count of surviving pairs at growing lengths remains open, as does exponential decay of $B_m/|S|$.

[Shell counts](data/conditional_h_shells.csv) · [Step probabilities](data/conditional_h_probabilities.csv) · [Depths](data/conditional_h_depths.csv) · [Refined exclusions](data/conditional_h_refined.csv) · [Prefix bounds](data/conditional_h_prefixes.csv)

Run `make check-conditional-h` to check the certificates and tables, `make reproduce-conditional-h` to regenerate the data, and `make conditional-h` to build the paper.

## Conditional costs and quantized losses

[**Where synchronized histories agree** · Ten-page PDF](output/pdf/collatz-synchronization.pdf) · [All 6,910 window and step combinations](experiments/sync-steps/results/H_steps.csv) · [Methods, data and replication](experiments/sync-steps/README.md)

At $m=126$, the main sample contains 118,061 histories in $H$. Among the 135,542 pairs agreeing modulo six at all eight continuation cuts, the conditional cost with one test due averages 1.82043 bits. Matching the input parity and outgoing trit explains much of the deviation from a model preserving only the window weights. A further 81,920 starts were reserved for replication. [Page 7](output/pdf/collatz-synchronization.pdf#page=7) compares all seven distributions, including the predicted past. [Page 8](output/pdf/collatz-synchronization.pdf#page=8) separates the two prespecified checks on the last sample. None of the retained starts shared a residue modulo $6^{48}$ at time zero.

## Summary after Claude's critique and proposal

[**What survives the next two blocks?** · Nine-page PDF](output/pdf/continuation-summary.pdf) · [LaTeX](note/continuation-summary.tex) · [Figures](src/plot_continuation_summary.py) · [Checks](src/check_continuation_summary.py)

This companion to the [original synthesis](output/pdf/synthesis.pdf) follows the [critique](output/pdf/critique.pdf), [proposal](output/pdf/proposal.pdf) and four subsequent papers. The absolute bound improved from exponent $0.93350281$ to $0.933472$. **Exponential decay of the conditional fraction $B_m/|S|$ remains open.** The summary explains why the improved count alone cannot be iterated and what the exact integer histories would have to do if decay failed.

[Geometry and the integer label, p. 2](output/pdf/continuation-summary.pdf#page=2) · [Four-block bound, p. 3](output/pdf/continuation-summary.pdf#page=3) · [Signed changes and paired histories, pp. 4–6](output/pdf/continuation-summary.pdf#page=4) · [Open estimate, p. 7](output/pdf/continuation-summary.pdf#page=7) · [Exact counts and samples, p. 8](output/pdf/continuation-summary.pdf#page=8) · [Where the proposals stand, p. 9](output/pdf/continuation-summary.pdf#page=9)

## Scattered runs on one integer pair

[**Scattered runs on one integer pair** · PDF](output/pdf/scatter.pdf) · [LaTeX](note/scatter.tex) · [Checks](src/check_scatter.py) · [Shells](data/scatter_shells.csv) · [Runs hit](data/scatter_runs.csv) · [Rotations](data/scatter_splits.csv)

**Exponential decay of $B_m/|S|$ remains open.** Starting from [Equation (36) of the preceding paper](output/pdf/run-agreements.pdf#page=21), the new argument controls how many separate runs the observations must hit. It preserves the integer quotient, both full histories and the multiplicity of every start.

* [Lemmas 1–4, pp. 5–8](output/pdf/scatter.pdf#page=5) count eight histories at a time. In a large group there are many pairs with more than $0.007m$ runs of agreeing letters in the first $\lceil0.61m\rceil$ positions. We can also keep their odd-step counts equal and their states congruent modulo growing powers of 2 and 3 at a growing number of cuts.
* [Theorem 9, p. 13](output/pdf/scatter.pdf#page=13) allows the selected positions themselves to hit at least $m/50000$ distinct maximal runs of 2 to 4000 agreeing bits. The upper comparison costs a subexponential factor and an exponentially small additive error. It works for an explicit order and almost every random order.
* [Theorem 11 and Corollary 12, pp. 15–16](output/pdf/scatter.pdf#page=15) give a test at one split. If decay fails, almost every order must have large counts at **every** rotation and split on the same population of passing starts. [Equation (39), p. 21](output/pdf/scatter.pdf#page=21) asks for a strict saving in the mean logarithm of the remaining count. [Equation (36) of this paper, p. 17](output/pdf/scatter.pdf#page=17), expresses this logarithm through the cumulative changes in completion probabilities.
* [Pages 18–20](output/pdf/scatter.pdf#page=18) distinguish exhaustive shells through $m=22$ from six larger samples of 4096 eligible starts each. At $m=126$ the seven observations hit seven separate runs in 62.71% of sampled matching selections on retained pairs. The independent-letter comparison gives 62.70%. These counts precede the asymptotic exclusions.

## Runs on two integer histories

[**Runs on two integer histories** · PDF](output/pdf/run-agreements.pdf) · [LaTeX](note/run-agreements.tex) · [Checks](src/check_run_agreements.py) · [Moments](data/run_moments.csv) · [Joint counts](data/run_joint.csv) · [Projections](data/run_projections.csv) · [Contiguous runs](data/run_windows.csv)

**The full exponential decay of $B_m/|S|$ remains open.** [Proposition 13 of the preceding paper](output/pdf/continuation.pdf#page=15) gives the length of each run of matching parities by a binary valuation. For two retained starts, let $C$ count the $m$ even continuation times at which their exact integer states agree modulo four. This means two consecutive agreeing bits. With $b=\lceil m/20\rceil$, the new count is

$$
D_b=\frac{4^b}{|S|^2\binom{m}{b}}\sum_{(n,n')\in G^2}\binom{C(n,n')}{b}.
$$

* [Theorems 3–4, pp. 5–7](output/pdf/run-agreements.pdf#page=5) give two thresholds. An upper rate for $\log_2 D_b/m$ strictly below $0.00107734$ implies [Equation (31) in the preceding paper](output/pdf/continuation.pdf#page=20). A rate strictly below $0.002$ suffices directly for exponential decay of $B_m/|S|$.
* [Theorems 7–8, pp. 9–11](output/pdf/run-agreements.pdf#page=9) prove a spacing bound for any fixed number of disjoint runs. A linear relation among the exact endpoint differences forces a longer run across a gap. A count in nested intervals handles mergers.
* [Theorems 10–11, pp. 13–14](output/pdf/run-agreements.pdf#page=13) restrict the obstruction to pairs with distinct terminal integers and $0.287<C/m<0.87$ that pass every stated interval test. The thresholds concern matching two-bit blocks. The earlier paper used individual bits.
* [Pages 15–17](output/pdf/run-agreements.pdf#page=15) combine a fixed run with positions sampled outside it. Failure of decay forces a common set of passing starts with many partners at every split. [Equations (35) and (36), p. 21](output/pdf/run-agreements.pdf#page=21) separate the remaining estimates for the original weighted sum and the direct decay test.
* [Pages 18–19](output/pdf/run-agreements.pdf#page=18) report exact counts through $m=34$. For $m=34$ the count normalized by the number of retained pairs is $1.000153175$. The prescribed sample in this range uses at most two positions. The asymptotic estimate needs a growing sample.

## Signed changes on one history

[**Signed changes on one history** · PDF](output/pdf/continuation.pdf) · [LaTeX](note/continuation.tex) · [Checks](src/check_continuation.py) · [Final comparisons](data/continuation_pairs.csv) · [Earlier comparisons](data/continuation_late.csv) · [Totals](data/continuation_totals.csv)

**Exponential decay of $B_m/|S|$ on the entire shell remains open.** Starting from [Corollary 10 of the four-block paper](output/pdf/four-block.pdf#page=13), the new argument keeps each start, its exact quotient after $2m$ steps and every subsequent parity. It pairs two such histories and multiplies $41/40$ for each agreement and $39/40$ for each disagreement.

* [Theorems 4–5, pp. 6–8](output/pdf/continuation.pdf#page=6) give $\liminf m^{-1}\log_2|S|>0.79193428$ and a uniform saving of $0.0000035$ bits per $m$ in every partial forecast on a specified family of prefixes. That family contains at least $2^{0.7654m}$ eligible starts eventually, yet its share of $S$ is exponentially small.
* [Theorems 9 and 11, pp. 11–13](output/pdf/continuation.pdf#page=11) reduce the final signed sum to pairs with distinct terminal integers and agreement strictly between 51.3% and 91.5%. If $Q_a$ counts the remaining ordered pairs with $a$ agreements divided by $|S|^2$, the [sufficient estimate on p. 14](output/pdf/continuation.pdf#page=14) is
  $$
  Q_a\le 2^{-m(1-h(a/(2m)))+o(m)}.
  $$
  Here $h$ is binary entropy. Uniformly in that range, this estimate would give $B_m/|S|\le 2^{-0.000051m+o(m)}$. The weaker weighted condition is [Equation (31), p. 20](output/pdf/continuation.pdf#page=20).
* [Propositions 13–14, pp. 15–16](output/pdf/continuation.pdf#page=15) express agreement runs by exact divisibilities and show why a partial past can give a false conclusion. Keeping the final $\lfloor0.12m\rfloor$ steps into the quotient but relaxing its earlier origin allows a population of size $\lfloor2^{0.8m}\rfloor$ in which every continuation passes.
* [Lemma 15 and Theorem 16, pp. 17–18](output/pdf/continuation.pdf#page=17) extend the comparison to every partial signed sum. Only cuts before $\lfloor1.35m\rfloor$ require a second estimate for paths that dip later. The [finite checks on p. 19](output/pdf/continuation.pdf#page=19) pass in 303 final and 201 shorter bins for $8\le m\le28$. These checks supply no asymptotic bound.

## The four-block bound

[**The four-block count** · PDF](output/pdf/four-block.pdf) · [Question and earlier comparisons](note/four-block-review.md) · [LaTeX](note/four-block.tex) · [Arithmetic checks](src/check_four_block.py) · [Shell totals](data/four_block_shells.csv) · [Odd-count groups](data/four_block_groups.csv) · [Signed increments](data/four_block_steps.csv)

[Theorems 1–2](output/pdf/four-block.pdf#page=1) prove the absolute saving proposed in Section 2 of the review. For all sufficiently large $m$,

$$
B_m\le |S|\le H_{m,2}\le 2^{0.933472m},\qquad H_{m,4}\le 2^{0.933472m}.
$$

The proof reduces the [earlier exponent](output/pdf/pair-transfer.pdf#page=28) by $0.00003081$. It bounds the larger population surviving an early test, uniformly in the prescribed upper digits. The actual integer determines the quotient at time $2m$ and every later parity. The two gains come from [averaging the unused part of a geometric gap](output/pdf/four-block.pdf#page=4) and [combining two estimates on the same link equality](output/pdf/four-block.pdf#page=8). [Page 12](output/pdf/four-block.pdf#page=12) compares the constants separately.

The stronger assertion that $B_m/|S|$ decays exponentially remains open. [Proposition 9 and Corollary 10](output/pdf/four-block.pdf#page=13) express the fraction through signed changes in a binomial tail evaluated on the same starts. The [measurements](output/pdf/four-block.pdf#page=14) through $m=34$ are independent of the proof. The four-block estimate supplies no contraction for subsequent blocks.

## Read the complete argument

[**Arithmetic Tensor Geometry and the Collatz Map** · one PDF](output/pdf/synthesis.pdf) · [LaTeX](note/synthesis.tex) · [Theorem guide](note/synthesis-guide.tex) · [Figures](src/plot_synthesis.py) · [Checks](src/check_synthesis.py)

This volume follows the original valuation and information-loss questions through the tensor construction, the marked $(2,3)$-adic solenoid and the first-wrap experiment. Its 86 steps include proof sketches and numerical examples. The guide locates 704 mathematical results and one reading note in the 67 source papers at [revision e520d60](https://github.com/johnjanik/ATG_Collatz/tree/e520d6070e05427e42a00d8140bc9231da90a74b).

* [Pages 4–16](output/pdf/synthesis.pdf#page=4) define the three clocks and the 48-row tensor, then separate the uniform price estimate from the direct address count.
* [Pages 17–31](output/pdf/synthesis.pdf#page=17) trace the collision, quotient, carry and matching arguments to the weighted occupancy problem.
* [Pages 32–37](output/pdf/synthesis.pdf#page=32) recover the two residue trees and explain the extra markings that select the solenoid.
* [Pages 38–57](output/pdf/synthesis.pdf#page=38) follow the experiment at resolution 729 to the [common-segment estimate](output/pdf/synthesis.pdf#page=57). The uniform price target and unrestricted first-wrap vanishing both remain open.
* [Numerical summary](output/pdf/synthesis.pdf#page=60) · [Theorem guide](output/pdf/synthesis.pdf#page=61) · [Open problems](output/pdf/synthesis.pdf#page=85)

## Critique and proposal

[**Compatibility does not force descent** (PDF)](output/pdf/critique.pdf) · [LaTeX source](note/critique.tex) · [Witness checks](src/check_critique.py)

Why binary prefixes, ternary endpoints and exact quotients cannot settle Collatz by themselves: the all-ones tower and the negative cycle satisfy every such constraint at every scale, so any descent proof must consume the archimedean place and quantify realization. Prepared by Claude (Anthropic) at the author's request.

[**A program for attacking Collatz inside ATG** (PDF)](output/pdf/proposal.pdf) · [LaTeX source](note/proposal.tex)

Four coordinated lines ordered by those constraints. The headline: a renewal composition of the proved direct-count exponent $\beta = .93350281$ would give $H_{m,L} \le 2^{(1-L(1-\beta)/2)m+o(m)}$, eventually zero for $L \ge 31$, excluding all divergent trajectories; the undecided branch of synthesis Step 67 is exactly the statement to close, and the archimedean site is the proposed weapon.

## Individual research notes

[Recurrence across resolutions (PDF)](output/pdf/resolutions.pdf) · [LaTeX source](note/resolutions.tex) · [Arithmetic checks](src/check_resolutions.py) · [Two-sided counts](data/resolution_cuts.csv) · [Arrival scan](data/resolution_scan.csv)

[Targets near powers of three (PDF)](output/pdf/phases.pdf) · [LaTeX source](note/phases.tex) · [Arithmetic checks](src/check_phases.py) · [Ternary counts](data/phase_lifts.csv) · [Early arrivals](data/phase_targets.csv)

[Positive returns to the Collatz solenoid (PDF)](output/pdf/returns.pdf) · [LaTeX source](note/returns.tex) · [Arithmetic checks](src/check_returns.py) · [Finite exclusion](data/return_sieve.csv)

[The Collatz solenoid and its branches (PDF)](output/pdf/solenoid.pdf) · [LaTeX source](note/solenoid.tex) · [Finite checks](src/check_solenoid.py)

[How much of the scale interval survives? (PDF)](output/pdf/scales.pdf) · [LaTeX source](note/scales.tex) · [Measured lengths](data/scale_lengths.csv) · [Eight-start cover](data/scale_cover.csv)

[What the Collatz tensors measure (PDF)](output/pdf/precision.pdf) · [LaTeX source](note/precision.tex) · [Shared precisions](data/precision_pairs.csv) · [Boundary examples](data/precision_runs.csv)

[Averaging the same suffixes (PDF)](output/pdf/average.pdf) · [LaTeX source](note/average.tex) · [Consecutive windows](data/average_windows.csv) · [Surviving origins](data/average_origins.csv)

[One integer in every row (PDF)](output/pdf/suffix.pdf) · [LaTeX source](note/suffix.tex) · [Visits at a fixed integer](data/suffix_cells.csv) · [Record words through 100 billion](data/suffix_scan.csv)

[Descent and recovery (PDF)](output/pdf/recovery.pdf) · [LaTeX source](note/recovery.tex) · [Recovery counts and heights](data/recovery.csv) · [Suffix witnesses](data/recovery_witnesses.csv) · [Optimal covers](data/recovery_covers.csv)

[Where the Collatz island goes (PDF)](output/pdf/island.pdf) · [LaTeX source](note/island.tex) · [140 starts](data/island_starts.csv) · [251 cells](data/island_cells.csv) · [39 resolutions](data/island_scales.csv)

[Bin occupancy at entropy depth (PDF)](output/pdf/bin-occupancy.pdf) · [LaTeX source](note/bin-occupancy.tex) · [Length certificates](data/bin_occupancy.csv) · [Binary increment](data/occupancy_seed.csv)

[How much probability must recur? (PDF)](output/pdf/aggregate-mass.pdf) · [LaTeX source](note/aggregate-mass.tex) · [Three-path probabilities](data/aggregate_mass.csv) · [Entropy-depth certificate](src/check_aggregate_depth.py)

[Two ratios at one reference quotient (PDF)](output/pdf/reference-ratios.pdf) · [LaTeX source](note/reference-ratios.tex) · [Reference ratio data](data/reference_ratios.csv)

[Global arithmetic compatibility (PDF)](output/pdf/global-compatibility.pdf) · [LaTeX source](note/global-compatibility.tex) · [Quotient precision](data/quotient_precision.csv) · [Weighted tests](data/quotient_compatibility.csv) · [Hidden mass](data/quotient_deficit.csv)

[Partner choices across bins (PDF)](output/pdf/varying-partners.pdf) · [LaTeX source](note/varying-partners.tex) · [Partner switches](data/varying_partners.csv) · [Two complete grids](data/partner_witness.csv)

[Recurrence at the exact quotient (PDF)](output/pdf/quotient-grids.pdf) · [LaTeX source](note/quotient-grids.tex) · [Block bounds](data/quotient_grids.csv) · [Cross-bin probabilities](data/quotient_faces.csv)

[Differences of packed trees (PDF)](output/pdf/tree-differences.pdf) · [LaTeX source](note/tree-differences.tex) · [Support and collision counts](data/tree_differences.csv)

[Trees of common ranks (PDF)](output/pdf/rank-trees.pdf) · [LaTeX source](note/rank-trees.tex) · [Weighted tree counts](data/rank_trees.csv)

[Matching the auxiliary histories (PDF)](output/pdf/matched-carries.pdf) · [LaTeX source](note/matched-carries.tex) · [Weighted matching costs](data/matched_carries.csv)

[Three readings of one terminal gap (PDF)](output/pdf/triple-carries.pdf) · [LaTeX source](note/triple-carries.tex) · [Three terminal examples](data/triple_forks.csv) · [Weighted carry tests](data/triple_weights.csv)

[Cancellations and carry failures (PDF)](output/pdf/separated.pdf) · [LaTeX source](note/separated.tex) · [Key comparisons](data/separated_keys.csv) · [Scalar census](data/separated_census.csv) · [Recurring offsets](data/separated_offsets.csv)

[Odd ranks and carry-only failures (PDF)](output/pdf/odd-queues.pdf) · [LaTeX source](note/odd-queues.tex) · [Queue certificate](data/odd_queues.csv) · [Partner laws](data/carry_laws.csv) · [Exact-bin census](data/carry_triples.csv)

[Signed carry windows (PDF)](output/pdf/carry-windows.pdf) · [LaTeX source](note/carry-windows.tex) · [Window comparisons](data/carry_windows.csv) · [Digit tests](data/carry_steps.csv) · [Terminal examples](data/carry_gadgets.csv)

[Parity and divisor proximity (PDF)](output/pdf/parity-residence.pdf) · [LaTeX source](note/parity-residence.tex) · [Certified rates](data/parity_residence.csv) · [Terminal counts](data/terminal_proximity.csv) · [Carry increments](data/ternary_increments.csv)

[Common divisors across progressions (PDF)](output/pdf/divisor-lists.pdf) · [LaTeX source](note/divisor-lists.tex) · [List and collision bounds](data/divisor_rates.csv) · [Divisor counts](data/divisor_lists.csv)

[Varying steps on Collatz lines (PDF)](output/pdf/stride.pdf) · [LaTeX source](note/stride.tex) · [Progression counts](data/stride.csv)

[Simultaneous recurrence at rank two (PDF)](output/pdf/recurrence.pdf) · [LaTeX source](note/recurrence.tex) · [Recurrence counts](data/recurrence.csv)

[Collisions and mixed projections (PDF)](output/pdf/collision-energy.pdf) · [LaTeX source](note/collision-energy.tex) · [Matching arrays](data/collision_arrays.csv) · [Moment bounds](data/collision_moments.csv)

[Signed differences across both triples (PDF)](output/pdf/cross-histories.pdf) · [LaTeX source](note/cross-histories.tex) · [Matching counts](data/cross_histories.csv) · [Moment bounds](data/cross_moments.csv)

[Counting stable pairs by their projections (PDF)](output/pdf/stable-bands.pdf) · [LaTeX source](note/stable-bands.tex) · [Directed pairs](data/stable_bands.csv) · [Moment bounds](data/band_moments.csv)

[Recurring lists of complete keys (PDF)](output/pdf/key-lists.pdf) · [LaTeX source](note/key-lists.tex) · [Three-key counts](data/key_lists.csv) · [Four-key counts](data/key_grids.csv)

[Joint support of two Collatz keys (PDF)](output/pdf/joint-support.pdf) · [LaTeX source](note/joint-support.tex) · [Overlap counts](data/joint_support.csv)

[Frequency of conserved families (PDF)](output/pdf/family-frequency.pdf) · [LaTeX source](note/family-frequency.tex) · [Participation counts](data/family_frequency.csv)

[Conserved forms on Collatz rectangles (PDF)](output/pdf/triple-forms.pdf) · [LaTeX source](note/triple-forms.tex) · [Multiword relations](data/triple_forms.csv) · [Order-18 estimates](data/form_rank.csv)

[Six words on a rectangle (PDF)](output/pdf/rectangle-pairs.pdf) · [LaTeX source](note/rectangle-pairs.tex) · [Rectangle counts](data/rectangle_pairs.csv) · [Order-18 estimates](data/rectangle_rank.csv)

[Seven words across anchors (PDF)](output/pdf/seven-returns.pdf) · [LaTeX source](note/seven-returns.tex) · [Seven-word counts](data/seven_returns.csv) · [Six-word counts](data/six_returns.csv)

[Common choices on complete grids (PDF)](output/pdf/grid-capacity.pdf) · [LaTeX source](note/grid-capacity.tex) · [Grid bounds and exact counts](data/grid_capacity.csv)

[Pairs across comparable bins (PDF)](output/pdf/bin-returns.pdf) · [LaTeX source](note/bin-returns.tex) · [Pair counts](data/bin_returns.csv) · [Grid counts](data/return_grids.csv)

[Seven remaining words (PDF)](output/pdf/pair-transfer.pdf) · [LaTeX source](note/pair-transfer.tex) · [Pair counts](data/pair_transfer.csv) · [Moment certificates](data/transfer_moments.csv)

[Counting large histories (PDF)](output/pdf/terminal-cores.pdf) · [LaTeX source](note/terminal-cores.tex) · [Terminal counts](data/terminal_cores.csv)

[Weak shifts on one history (PDF)](output/pdf/window-fibers.pdf) · [LaTeX source](note/window-fibers.tex) · [Exterior counts](data/window_fibers.csv)

[Synchronized intervals (PDF)](output/pdf/renewal-intervals.pdf) · [LaTeX source](note/renewal-intervals.tex) · [Interval counts](data/renewal_intervals.csv)

[Translation entropy (PDF)](output/pdf/translation-entropy.pdf) · [LaTeX source](note/translation-entropy.tex) · [Translation counts](data/translation_stats.csv)

[Reading Equation (14) (PDF)](output/pdf/reading-equation-14.pdf) · [LaTeX source](note/reading-equation-14.tex) · [Translation check](src/check_reading.py)

[Anchor probabilities (PDF)](output/pdf/anchor-probabilities.pdf) · [LaTeX source](note/anchor-probabilities.tex) · [Finite ratios](data/anchor_ratios.csv)

[Recurring signed differences (PDF)](output/pdf/recurring-differences.pdf) · [LaTeX source](note/recurring-differences.tex) · [Finite results](data/recurring_scores.csv)

[How many bins can recur? (PDF)](output/pdf/bin-populations.pdf) · [LaTeX source](note/bin-populations.tex) · [Finite results](data/bin_pairs.csv)

[Scattered Collatz bins (PDF)](output/pdf/scattered-bins.pdf) · [LaTeX source](note/scattered-bins.tex) · [Finite results](data/)

[Collatz links and high digits (PDF)](output/pdf/link-windows.pdf) · [LaTeX source](note/link-windows.tex)

[Prefixes with a common completion set (PDF)](output/pdf/fixed-completions.pdf) · [LaTeX source](note/fixed-completions.tex)

[Translations at one anchor (PDF)](output/pdf/anchor-translations.pdf) · [LaTeX source](note/anchor-translations.tex)

[Compatible suffixes (PDF)](output/pdf/compatible-suffixes.pdf) · [LaTeX source](note/compatible-suffixes.tex)

[Quotient forecasts (PDF)](output/pdf/quotient-forecasts.pdf) · [LaTeX source](note/quotient-forecasts.tex)

[Surviving lifts (PDF)](output/pdf/surviving-lifts.pdf) · [LaTeX source](note/surviving-lifts.tex)

[Quotient populations (PDF)](output/pdf/quotient-populations.pdf) · [LaTeX source](note/quotient-populations.tex)

[The product across all blocks (PDF)](output/pdf/joint-product.pdf) · [LaTeX source](note/joint-product.tex)

[Counting the same nine lifts (PDF)](output/pdf/lift-ranks.pdf) · [LaTeX source](note/lift-ranks.tex)

[Carry signs and the last quotient (PDF)](output/pdf/carry-signs.pdf) · [LaTeX source](note/carry-signs.tex)

[Shared digits in nine Collatz suffix sets (PDF)](output/pdf/shared-digits.pdf) · [LaTeX source](note/shared-digits.tex)

[Joint bounds for the moment increments (PDF)](output/pdf/joint-increments.pdf) · [LaTeX source](note/joint-increments.tex)

[The common remainder (PDF)](output/pdf/common-remainder.pdf) · [LaTeX source](note/common-remainder.tex)

[Separation and the ninth moment (PDF)](output/pdf/ninth-moment.pdf) · [LaTeX source](note/ninth-moment.tex)

[Endpoint collisions and repeated residuals (PDF)](output/pdf/endpoint-collisions.pdf) · [LaTeX source](note/endpoint-collisions.tex)

[The lifted Collatz path and later shift bits (PDF)](output/pdf/lifted-cancellation.pdf) · [LaTeX source](note/lifted-cancellation.tex)

[Winding geometry and cancellation (PDF)](output/pdf/cancellation.pdf) · [LaTeX source](note/cancellation.tex)

[Shift overlap in the Collatz tensor (PDF)](output/pdf/shift-overlap.pdf) · [LaTeX source](note/shift-overlap.tex)

[Original research note (PDF)](output/pdf/atg-collatz.pdf) · [LaTeX source](note/atg-collatz.tex)

**Research status.** The uniform ATG price bound for the 48-row tensor at the unit equilateral placement with $1/\log_2 3\le k/m\le0.636$ is now $\mathcal P\le45.609576m+o(m)$. The target $45m+o(m)$ remains open. [Counting starts directly](output/pdf/four-block.pdf#page=3) gives $\max_u h_u\le2^{0.933472m}$ for two successive blocks at all sufficiently large $m$, improving on the exponent $0.946$ sought in Proposition 5 of the original note. This holds for every upper address, including $u=1$. Both bounds are asymptotic. The earlier strict price bound holds through $m=419$ and the separate exclusion of nine mutually separated endpoints holds through $m=122$. Divergence and nontrivial positive cycles remain open.

## Can the same targets recur across consecutive resolutions?

[Recurrence across resolutions](output/pdf/resolutions.pdf) pursues [Equation (56), p. 33](output/pdf/phases.pdf#page=33). **Unrestricted first-wrap vanishing at $k\sim20\log_2 N$ remains open.** We can now require one positive orbit segment, one set of separated targets, the same successful blocks for each target and a common interval of resolutions. The remaining issue is whether enough of the original starts can reach those targets.

* [Pages 4–9](output/pdf/resolutions.pdf#page=4) determine the exact interval for each recorded arrival. The two wrap boundaries cost $O(K/q_K)$ in the unnormalized sum. After trimming them, a single greedy selection loses at most one target per active resolution in the ordered lists. Equation (18) gives an equivalent test over all positive thresholds.
* [Theorem 6, pp. 10–11](output/pdf/resolutions.pdf#page=10) determines the maximum fraction of the height interval that can persist in the ordered limit. It is one for an interior exceptional speed, one half when only endpoints occur, and zero when there is no exceptional component.
* [Pages 12–23](output/pdf/resolutions.pdf#page=12) use the joint Gaussian limit from [Leen’s preprint](https://doi.org/10.5281/zenodo.23269488) as an additional input. Theorem 10 bounds the separated count by the area covered by the orbits’ log heights and eligible resolutions. For a time window of half-width $\sqrt k$, the normalized population is positive exactly below $0.369730\ldots$ times the largest exceptional component density. That density is unknown. The interval and integer tests do not require this additional input.
* [Theorems 14–16, pp. 24–32](output/pdf/resolutions.pdf#page=24) impose binary and ternary parity restrictions on the two sides of the same visit. After taking the union over all splits of a segment of length $H$, the fraction of a relevant power band passing this local test is of order $H^{-1/2}2^{-\Lambda H}$ with $\Lambda=0.063917369\ldots$. In the interior bands the lower bound persists for families on the same segment and consecutive resolutions before imposing the arrival mass.
* [Computation 18, pp. 35–36](output/pdf/resolutions.pdf#page=35) finds 933,126,742 primary visits with $8y<n\le16y\le2^{28}$ and $y\ge2$. The maximum possible resolution ratio is $446/\log_2(16\cdot4{,}589{,}716)=17.068520975\ldots$. This excludes the targets of Equation (56) through $k=532$ for $0<\eta\le1$.
* [Theorem 19 and Proposition 20, pp. 37–41](output/pdf/resolutions.pdf#page=37) give a stronger restriction independent of the shrinking tolerance. With $M=j\log_2 3$, a counterexample needs many targets of one common type in a set of relative size $O((q_K/\sqrt M)2^{-0.0860273461\ldots M})$ near $3^j$. The exponent is sharp in the ordered limit when the arrival mass is omitted.
* [Equation (68), p. 42](output/pdf/resolutions.pdf#page=42) asks whether the maximum number on one such history with the required mass is $o(\sqrt K/q_K)$. The exponential bound counts integers in each band. A single orbit could be concentrated among those integers.

## How many targets can lie near different powers of three?

[Targets near powers of three](output/pdf/phases.pdf) studies [Equation (58), p. 32](output/pdf/returns.pdf#page=32) using the arrival arc from [Corollary 16, p. 29](output/pdf/returns.pdf#page=29). **Unrestricted first-wrap vanishing at $k\sim20\log_2 N$ remains open.** The new tests keep the genuine positive integer starts, the stopping convention and the first wrap.

* [Pages 2–5](output/pdf/phases.pdf#page=2) define the population and subtract the usual descent time from the arrival count. In any resulting window of width $O(\sqrt k)$, at most $O(\sqrt k/\log k)$ qualifying targets lie in the original arc. In the narrower band $3^j\le y<3^{j+k^{-1/16}}$ the bound becomes $O(k^{7/16})$. Equation (13) gives the equivalent little-$o$ test with the order of limits specified.
* [Theorems 5 and 8, pp. 11–17](output/pdf/phases.pdf#page=11) distinguish the two angular averages. At one target the first arrival harmonic has magnitude at least $0.335884\ldots$ times the mass up to $o(1)$, even on $(8y,16y]$. Across targets a shrinking arc selects its width’s share of the continuously weighted mass up to an additive error. Equation (29) brackets the sharp cutoffs.
* [Theorem 10 and Corollary 11, pp. 18–21](output/pdf/phases.pdf#page=18) count targets near powers with exponents at least $q_K$ apart. The denominator $q_K$ is defined in Equation (32). Failure forces order $\sqrt K/q_K$ such targets per window, recurring on a common interval of order $\eta K$ successive resolutions. [Equation (41), p. 22](output/pdf/phases.pdf#page=22) gives an angular distribution formula within the moving window before imposing separation.
* [Pages 23–28](output/pdf/phases.pdf#page=23) use nested ternary prefixes of one real number for all the powers at one center. For any fixed positive integer prime to three, sufficiently short chains reach it at a common time with positive probability and exact terminal quotients. Equation (50) shows how the allowed arrival phases move with the target.
* [Proposition 15 and the example, pp. 29–32](output/pdf/phases.pdf#page=29) give positive integer families with many early arrivals near powers of three. Each of the 15 finite families has at least $2^{162}$ starts. They arrive before the first wrap and supply no counterexample.
* [Equation (56), p. 33](output/pdf/phases.pdf#page=33) isolates the remaining estimate. Average over resolutions with one time center fixed. The normalized count is bounded. Proving it tends to zero would establish unrestricted vanishing.


## Can a positive integer return meet the exceptional fractal?

[Positive returns to the Collatz solenoid](output/pdf/returns.pdf) follows [Theorems 13–14, pp. 17–19](output/pdf/solenoid.pdf#page=17). Write $T$ for the shortcut and $W_s$ for the number of odd inputs through $s$ shortcuts. A positive integer is exceptional when $W_s/s$ has a limit point in $[0.648863\ldots,0.672489\ldots]$, with exact endpoints on [page 2](output/pdf/returns.pdf#page=2). The earlier first-wrap reduction identifies the absence of these marks with unrestricted vanishing for every $k\sim20\log_2 N$.

* [Theorems 1–2, pp. 3–4](output/pdf/returns.pdf#page=3) show what a single exceptional integer would force. The exceptional positive labels would have natural density strictly between zero and one, despite the ambient Haar-null set. At arbitrarily large $y$ a positive fraction of starts in $(8y,16y]$ would visit that **same integer** in the first-wrap strip. One grid works in every residue class of every modulus through $2^{\sqrt{\log_2 y}}$, even for blocks of $\lfloor(\log_2 y)^{1/5}\rfloor$ consecutive terms in each progression.
* [Pages 5–16](output/pdf/returns.pdf#page=5) derive a quantitative meeting bound, compare a progression with an interval, prove the density statement and place the moving target inside the actual strip, including at the limiting speeds. [Equation (8)](output/pdf/returns.pdf#page=4) gives the largest limiting fraction as the largest density of a component containing an exceptional label.
* [Theorem 8 and Corollary 9, pp. 17–18](output/pdf/returns.pdf#page=17) show that $o(\sqrt{\log N})$ division counts cannot supply this mass. A counterexample needs at least order $\sqrt{\log y}$ different times, each delivering at least order $y/\sqrt{\log y}$ starts to $y$.
* [Pages 19–20](output/pdf/returns.pdf#page=19) compare the entire array of division and odd counts across odd moduli. Equation (36) is an equivalent weighted pair estimate. Equation (37) gives a bound on unweighted pairs that still allows the required population. **The positive intersection question and unrestricted vanishing remain open.**
* [Pages 21–23](output/pdf/returns.pdf#page=21) exclude early factor repetitions, show that the surviving symbolic set still has the full exceptional dimension and give an equivalent shorter parity-window test after the usual descent time.
* [Pages 24–26](output/pdf/returns.pdf#page=24) independently verify convergence through $2^{43}$, well within the range of published computations. The [integer sweep](src/return_sieve.cpp) and [counts](data/return_sieve.csv) use prefix descent, smaller predecessors and exact terminal quotients.
* [Theorem 15 and Corollary 16, pp. 27–29](output/pdf/returns.pdf#page=27) use the finite cutoff in an integrated shell estimate. After the first odd step the ternary coordinate eliminates one in every three lifts. The resulting correction below $0.4$ bits permits at most one odd count per division count at a sufficiently large fixed target. In the narrower interval $(8y,129y/16]$, distinct arrival times must differ by at least three. Equation (53) gives a Fourier test on the circle of logarithmic heights.
* [Theorem 17, pp. 30–32](output/pdf/returns.pdf#page=30) counts how many different targets one grid can sustain near powers of three. For a fixed positive threshold the upper bound is $O(k/\log k)$ in each arc of length $16/\log_2 k$ on the $\log_3 y$ circle. Failure of vanishing forces at least order $\eta k/\log k$ targets in **every** such arc on arbitrarily large common grids when $|k/\log_2(16y)-20|\le\eta$. Equation (58) isolates the remaining count.

## How do the two trees fit into a single space?

[The Collatz solenoid and its branches](output/pdf/solenoid.pdf) develops John Janik's proposal to suspend simultaneous integer addition on the binary and ternary residue trees. It also returns to [Equation (54), page 29](output/pdf/scales.pdf#page=29) of the exceptional-scale calculation.

* [Pages 2–4](output/pdf/solenoid.pdf#page=2) identify each suspended level with a circle and the limit with the $(2,3)$-adic solenoid. Theorem 2 proves uniqueness under a dense real homomorphism and the marked integer completion. A first return at time one removes the remaining choice of parametrization. The affine lift in (5) retains the translation, which would disappear if added in all three coordinates.
* [Pages 5–8](output/pdf/solenoid.pdf#page=5) realize both ATG rank comparisons as exact distances between forward and inverse images of the two tree roots. Each pair of vertex levels in the height slice, modulo simultaneous translation, gives one of the finite circles.
* [Pages 9–11](output/pdf/solenoid.pdf#page=9) prove that one continuous self-map of the solenoid agrees with $k$ Collatz shortcuts on at most $2^{-k}\binom{k}{\lfloor k/2\rfloor}$ of the positive integers in upper density. This bound is sharp. The ordered global branches for constants 1 and 5 are topologically distinct even though multiplication by 5 conjugates the rules on the transversal.
* [Pages 12–15](output/pdf/solenoid.pdf#page=12) identify the stationary law above fair binary parity with the ternary Syracuse series. Every finite simultaneous cell contains positive integer labels reaching 1 and negative integer labels reaching the cycle through $-5$.
* [Pages 16–19](output/pdf/solenoid.pdf#page=16) express the signed excess as an antipodal comparison on each circle. For any fixed nonempty finite label set, the common translations passing the block test at arbitrarily late depths for every small tolerance are dense and Haar null. Their binary Hausdorff dimension is $0.93507895\ldots$, with the full ternary coordinate free. **Whether the unshifted positive labels can pass remains open.**

## How much of the scale interval survives?

[The new note](output/pdf/scales.pdf) pursues [Equation (41), page 27](output/pdf/precision.pdf#page=27). In a fixed band $[Y,2Y]$ the exceptional set $\mathcal E$ consists of scales with missed fraction below $T=2^{-0.04M}$. The target is $|\mathcal E|\le Y-T$ at arbitrarily large fixed $Y$, with one fixed tolerance per band and all sufficiently large depths. **This target and unrestricted first-wrap vanishing at $k\sim20\log_2 N$ remain open.**

* [Pages 3–9](output/pdf/scales.pdf#page=3) give an exact interval algorithm. Link each active integer to the next minimum of multiplicative gain on its actual orbit. Theorem 2 bounds the exceptional length by the union $\mathcal U$ of one interval per connected component. At fixed $Y$, $0\le\mathcal U-|\mathcal E|\le12 K e_M=o(T)$ eventually, where $K$ counts active labels and $e_M$ is given in (10). Failure of vanishing would force a single path across the whole band at arbitrarily late depths.
* [Pages 10–13](output/pdf/scales.pdf#page=10) give two Fourier bounds using the marked binary and ternary addresses. The cycle through $-5$ produces a persistent signal for a periodic binary measurement. The preceding least quotient or the parity of the ternary endpoint removes that signal.
* [Pages 14–20](output/pdf/scales.pdf#page=14) show that every scale is exceptional at large depth if $v=(\log_2 H)/M$ stays in a compact subinterval of $(a,b)$ and the fixed tolerance is sufficiently small. At the prescribed division count $\lceil\log_2(2H)\rceil+10$, the qualifying starts attain the full binomial exponent $v\log_2 v-(v-1)\log_2(v-1)$. This rules out a bound uniform over moving scales.
* [Pages 21–24](output/pdf/scales.pdf#page=21) give a computational exclusion for every $3Y\le2^{40}$, $0<\delta<0.003$ and $\lfloor\delta M\rfloor\ge1$. There are no crossings and $\mathcal L=1$ throughout. At the other extreme, eight explicit starts cover the closed interval $[2^{3133},2^{3134}]$ at $M=2100$ and $\delta=0.002$.
* [Pages 25–28](output/pdf/scales.pdf#page=25) remove all word restrictions except length and weight in a second pair of equivalent tests. The even binary frequencies give a binomial average. [Equation (58)](output/pdf/scales.pdf#page=31) asks only for the positive part of the signed sum over odd frequencies to vanish in the stated limits. Proposition 11 shows that separate decay of the sine and cosine contributions is impossible.
* [Pages 29–31](output/pdf/scales.pdf#page=29) retain integer counts. For $K_F>0$ candidate labels in the fixed band set $L_F=K_F+\nu_2(K_F!)<2K_F$. One crossing forces a positive odd-frequency excess in **every** block of $L_F$ consecutive odd depths in the run. A single block without such an excess would exclude the whole band from the exceptional set. [Equation (54)](output/pdf/scales.pdf#page=29) gives the exact recurrence condition.

## What geometry do the Collatz tensors identify?

[What the Collatz tensors measure](output/pdf/precision.pdf) starts from the two integer branch matrices. It also pursues [Equation (34), page 16](output/pdf/average.pdf#page=16). **The requested lower bound at arbitrarily large fixed scales and unrestricted first-wrap vanishing remain open.**

* [Pages 2–8](output/pdf/precision.pdf#page=2) recover two linked rooted trees from exact two-site ranks. They measure binary precision shared at the input and ternary precision shared at the output. Their depths give the signed real log gain. Four genuine paths rule out representing a positive sum of these tree distances by one additive tree. Unmarked probes give identical results for $3x+1$ and $3x+5$. Reference labels detect the integer lift. These measurements do not select a unique ambient manifold.
* [Pages 11–17](output/pdf/precision.pdf#page=11) compare the mean missed fraction to the last depth with uniform error $O(2^{-(\lambda_- -\delta)M}/(nH))$. A skipped minimum costs at least an inverse power of $M$. Corollary 7 tests the exact joins, far edge and least terminal height at a single depth after the common offsets have been selected.
* [Pages 18–23](output/pdf/precision.pdf#page=18) prove a rank and multiplicity bound for the actual next binary digits of least representatives. A construction with exponentially many starts at one growing scale proves a sharp worst exponent of $0.097951\ldots$ for $\inf_{H\ge1} H\mathcal L(H,M,\delta)$ as the tolerance decreases. Thus the threshold in depth must be allowed to depend on $H$.
* [Pages 24–27](output/pdf/precision.pdf#page=24) show that a fixed exception would force tiny deficits at the same depths across almost every scale in a growing interval. **Corollary 11** gives an equivalent test. For arbitrarily large fixed $Y$, one fixed $0<\delta<0.003$ must work at every sufficiently late $M$. The scales $H\in[Y,2Y]$ with $\mathcal L\ge2^{-0.04M}$ need only have total length at least $2^{-0.04M}$ and can change with $M$.
* [Pages 28–30](output/pdf/precision.pdf#page=28) give the finite exclusion $\mathcal L=1$ for $3H/2\le10^{11}$ and $M\ge345$ when $n\ge1$. The two last survivors also occur in the original island. Four separate examples with growing scales reach depth 16,422. Both direct gaps and telescoped boundary sums certify the measured exponents.

## Does averaging the same suffix origins remove the exceptional speeds?

[Averaging the same suffixes](output/pdf/average.pdf) follows [Corollary 11 and Equation (34)](output/pdf/suffix.pdf#page=23). **Unrestricted first-wrap vanishing at $k\sim20\log_2 N$ remains open.** The average can retain the entire weight of an exceptional family of paths that eventually meet.

* [Pages 4–7](output/pdf/average.pdf#page=4) reduce the original average to a sum over classes of intersecting odd orbits. Each class has a single limiting weight and one frequency per window. Partitioning into $J$ blocks permits an upper bound with the exact same origins throughout each block, at twice the tolerance and additive cost $O(H^{-0.06649719}/J)$.
* [Pages 8–12](output/pdf/average.pdf#page=8) assign disjoint intervals to qualifying suffixes of one path. The original weight with bounded delays is $O_Q(1/H)$ there. A portion of the weight has a strict finite upper bound of $2/H$. The gaps between successive intervals telescope over consecutive depths.
* [Pages 13–16](output/pdf/average.pdf#page=13) show why strictness can disappear in the limit. On the interval $[3H/2,3H]$ the missing fraction is $\mathcal L$. At fixed $H$ its upper exponential decay rate is zero or belongs to $[0.043806\ldots,0.097951\ldots]$. [Equation (34)](output/pdf/average.pdf#page=16) asks for a rate strictly below the lower endpoint at arbitrarily large fixed scales, with the depth limit taken first.
* [Pages 17–20](output/pdf/average.pdf#page=17) compare the two averages through $10^{11}$. At $H=3\cdot10^{10}$ and tolerance $1/40$, the smallest measured mean deficit is about $3.16\cdot10^{-18}$ on four consecutive depths. The maximizing start, 43,006,996,479, reaches 1 in 603 divisions. This scan includes every possible contributor to the bounded interval. The original unrestricted sums can also receive contributions from above the cutoff.

## Can suffixes rule out the exceptional growth rates?

[One integer in every row](output/pdf/suffix.pdf) follows [Theorem 7](output/pdf/recovery.pdf#page=9) and the [suffix construction](output/pdf/recovery.pdf#page=13). **Unrestricted first-wrap vanishing for $k\sim20\log_2 N$ remains open.** A failure would impose simultaneous constraints on the paths entering a growing orbit and on suffixes of that orbit itself.

* [Pages 3–8](output/pdf/suffix.pdf#page=3) give an equivalent test with a single terminal integer. Write $m=\log_2 N$. Failure forces at least $a_\varepsilon N/\sqrt m$ distinct starts per cell in all 30 rows, in all but $\varepsilon\sqrt m$ columns of a run of $\lfloor\sqrt m\rfloor$ columns. The terminal integer is the same across these cells. Any $o(\sqrt m)$ cells at one integer carry $o(N)$ starts.
* [Pages 9–14](output/pdf/suffix.pdf#page=9) force at least $N^{1-\varepsilon}$ starts in every eligible cell of a run of $\delta m$ columns, for entire intervals of cutoffs. Both boundary speeds are included. A construction fills 750 cells at one integer at a different ratio of resolution to sample size.
* [Pages 15–19](output/pdf/suffix.pdf#page=15) reverse the odd-to-odd steps. At depth $d$ and division count $s$, let $Y$ be the odd least ternary representative and $b'=Y2^s/3^d$. The sum of $1/b'$ over the prescribed words tests the exceptional speeds. The proved ATG estimate gives an upper bound $O(H^{-0.06649719})$ on the limiting weight with $b'>H$.
* [Pages 20–24](output/pdf/suffix.pdf#page=20) use last crossings to produce simultaneous suffixes in consecutive intervals of ratio $3/2$. The same origins must persist over runs of depths. Equation (34) gives an equivalent goal. The limiting average weight above $H$ must be strictly below $2/H$ at arbitrarily large fixed $H$. The depth limit comes before shrinking the speed tolerance. The two tests of Theorem 8 also work on square depths alone.
* [Pages 25–28](output/pdf/suffix.pdf#page=25) check the original island and scan every odd origin through $10^{11}$. The last match to the closed multiplicative speed interval occurs at 300 odd steps from 83,987,887,551. Nine shifts of this path meet the simultaneous test in seven consecutive intervals at depth 265. This start reaches 1 after 737 divisions.

## Can a trajectory fall far below its start and then recover?

[Descent and recovery](output/pdf/recovery.pdf) takes up the [page 14 obstruction](output/pdf/island.pdf#page=14) at $m=\log_2 N$ and $k\sim20m$. The first wrap means $k\le E<2k$ divisions. **Among starts through $N$ that reach 1, the fraction ever hitting the strip and the pooled fraction of steps contributed by first-wrap hits both vanish.** This is unconditional for the completed sample. The all-start question at a prescribed cutoff remains open.

* [Pages 3–6](output/pdf/recovery.pdf#page=3) apply the earlier Theorem 10 after entry into a fixed bounded range. The number avoiding the initial drop is $O(N^{h(0.98/\log_2 3)}/\sqrt m)$, with binary entropy exponent about $0.959226$. The typical first time to the global minimum is $cm+O_{\mathbb P}(\sqrt m)$ divisions, with $c=1/(1-\tfrac12\log_2 3)\approx4.819$. Deep falls followed by recovery to any fixed fraction of the start are rare up to that minimum and through the first repeat on eventually periodic paths.
* [Pages 7–8](output/pdf/recovery.pdf#page=7) prove that the least area carrying any fixed proportion strictly between 0 and 1 of completed paths is $\Theta(1/\sqrt m)$. For the full support even the cells visited with both parities occupy at least $0.30117\%$ of the square in the limit inferior.
* [Pages 9–14](output/pdf/recovery.pdf#page=9) reduce vanishing of the first-wrap hitting probability for **every** $k\sim20m$ to an exact condition. For every fixed divergent shortcut orbit starting at $b$, the speeds $\log_2 T^j(b)/j$ must avoid subsequential limits in $[1/(40-c),1/(20-c)]$. For nearest-integer rounding, Theorem 7(ii) resolves the boundary to within the scale $\sqrt m$. Recovery to a fixed fraction without the strip test has the one-sided criterion on page 12. Pages 13–14 show how one high point at a speed in that interval would fill all 30 rows across a positive fraction of consecutive columns at suitable cutoffs.
* [Pages 15–17](output/pdf/recovery.pdf#page=15) give an exact condition for normalized visit counts. A failure requires one fixed divergent orbit to spend a positive fraction of the time interval $[(20-c)r,(40-c)r]$ within bounded log distance of height $r$ infinitely often. For any fixed positive threshold only a bounded number of exponents $r\in[M,2M)$ can have a cutoff $2^r\le N<2^{r+1}$ exceeding that threshold. The count of visits here concerns the first wrap only.
* [Page 18](output/pdf/recovery.pdf#page=18) replays the finite search. At $N=10^{11}$ and $k=731$, 120 of 135 contributors exceeded their earlier minimum inside the strip. All stayed below $1.5\cdot10^{-6}$ times their starting value there. [Page 19](output/pdf/recovery.pdf#page=19) shows how one source path generates 17 starts visiting 196 of the 251 original cells. Six contributing sources suffice for the full footprint and five reach at most 250 cells. [Pages 20–33](output/pdf/recovery.pdf#page=20) give proofs and sources for the descent estimate under uniform sampling and the positive lower density of predecessors. The note uses Tao's published first-passage and mixing estimates and includes proofs of the auxiliary results adapted from the cited preprints.

## Do the islands vanish as resolution grows?

[Where the Collatz island goes](output/pdf/island.pdf) reconstructs the strip in §7 of the trefoil revision. For all starts from 1 through $10^{11}$, **140 starts account for every one of the 3,233 visits to the 251 cells**. On the first contributing path, the step from 70 to 35 takes the counters from $(728,442)$ to $(729,442)$. Reducing modulo 729 puts the second cell on the opposite edge of the plot.

* [Pages 2–6](output/pdf/island.pdf#page=2) locate the crossing and prove the finite count. Keeping the strip 30 cells wide at the nearest slope, it empties at resolution 767. The same points survive in the main band. Using the manuscript's total of 23,268 occupied cells, the area covered by the whole sample is $23{,}268/k^2$ for every $k\ge729$.
* [Theorems 5–7](output/pdf/island.pdf#page=8) use the [two-block address estimate](output/pdf/pair-transfer.pdf#page=28) to bound visits below $X$ on any path of distinct states by $O(X^\beta)$, with $\beta=0.93350281$. The fraction of time in the first wrapped strip tends to zero uniformly for $n\le N=o(k^{1/\beta})$. This extends to all wraps when the largest value $P$ has $o(k)$ bits.
* [Theorem 8 and Corollary 9](output/pdf/island.pdf#page=11) compare pairs of visits on the same paths. For $N=o(K^{1/\beta})$, only a bounded number of resolutions in $[K,2K)$ can carry any fixed positive fraction of time in the strip, with no peak restriction. The sample and pooling weights must be common to those resolutions.
* [Theorem 10](output/pdf/island.pdf#page=13) bounds the area of **all** occupied cells by $O(P^\beta/k^2)$ for any collection of paths of distinct states. [Page 14](output/pdf/island.pdf#page=14) explains the remaining problem for $k\sim20\log_2 N$, where a path could fall far below its start and then recover.
* [Pages 15–16](output/pdf/island.pdf#page=15) construct terminating witnesses of both parities for every cell at any fixed resolution. With sufficiently many starts the grid fills. Even full coverage of the strip is compatible with exponentially small first-wrap hitting probability in a growing sample. [Proposition 14](output/pdf/island.pdf#page=17) shows that 30 specially chosen terminating paths suffice to cover the strip on their first wraps.

## Does the trefoil determine the site geometry?

The ATG price of a shared binary wire measures the distance between its sites. Four equally spaced points on the trefoil with intrinsic arclength violate the squared quadrilateral inequality for these distances. A shortest closed geodesic gives the same obstruction on a flat torus. The trefoil embedded in Euclidean space with chord distances remains a possible placement.

At fixed times $i$, an exact winding coordinate $ai-bk_i$ with $b\ne0$ determines the cumulative odd count $k_i$ and conversely. Relabeling it cannot distinguish the trefoil slope from other slopes. Sections 1–2 of [Winding geometry and cancellation](output/pdf/cancellation.pdf) give a test for a stronger geometric claim. Hold the output tensor and sites fixed, change the auxiliary geometry, and compare the resulting bounds including the cost of transporting labels.

## The tensor question in Sections 6–7

After merging repeated endpoints, let $X$ be the set of first-block endpoints modulo $2^m$ at weight $k$ and $Y$ the set of permitted continuations. Each upper-bit choice $u$ acts by a shift $s=3^k u$. The matrix of that shift has rank $r_s=|X\cap(Y-s)|$. The tensor combines 48 independent rows at the **same shift**. The rank-moment test

$$
\sum_s r_s^{32}\le 2^{30m+o(m)}
$$

would imply the proposed cost bound $45m+o(m)$. Each rank counts distinct matching endpoints for one weight. The original note's moment of $h_u$ counts starts with multiplicity across all weights.

### Can the entropy-depth occupancy test work at growing lengths?

[Bin occupancy at entropy depth](output/pdf/bin-occupancy.pdf) follows [equation (20) and Proposition 11](output/pdf/aggregate-mass.pdf#page=22). Write $M=m/10^6$. At a cut $a=\lfloor\lambda m\rfloor$ with critical prefix weight and $0<\lambda<H_2(p)$, even the mean number of suffixes per low class is $2^{(1-H_2(p))a+O(\log m)}$. [Theorem 1](output/pdf/bin-occupancy.pdf#page=3) explains the loss in multiplying the two maxima.

* [Pages 4–8](output/pdf/bin-occupancy.pdf#page=4) count placements by the seventh power of bin size. Any fixed positive share of an allowed rank-two population requires bins with at least $111.08825M-o(m)$ bits of occupancy. Conditional second moments must accumulate at least $40.7795M-o(m)$ bits on the same quotient under every grouping of the fine cuts.
* [Theorems 7 and 11](output/pdf/bin-occupancy.pdf#page=9) give a bound using equal sums of four suffix shifts within each low class. Even after [removing frequent remainders](output/pdf/bin-occupancy.pdf#page=13), the required excess persists among separated quadruples. [Corollary 12](output/pdf/bin-occupancy.pdf#page=16) leaves the first $30M+o(m)$ positions unread. [Equation (44), page 26](output/pdf/bin-occupancy.pdf#page=26) asks how many low classes sustain the remaining excess. This sufficient count and the general short-withholding estimate $\mathcal T=o(m)$ remain open.
* [Theorem 14](output/pdf/bin-occupancy.pdf#page=19) rules out twelve distinct words per bin at every critical weight through $m=88$. At $m=52$ the maximum is exactly three among **1,857,112,329,035** surviving words of weight 33, with no prescribed intermediate cut.
* [Theorem 15](output/pdf/bin-occupancy.pdf#page=20) independently improves the uniform price coefficient from $45.609590$ to $45.609576$ by evaluating the binary correlation increment directly at depth 26. The target remains $45$.
* [Theorem 16, pages 24–25](output/pdf/bin-occupancy.pdf#page=24) keeps the same six shared words and one private partner. For every grouping, the product of the counts of common block translations must exceed $2^{0.61260m}$ outside exponentially small placement probability. The same tuple must avoid all the small relations in equation (41).

### How much probability must recur at entropy depth?

[How much probability must recur?](output/pdf/aggregate-mass.pdf) quantifies [equation (32) of the preceding note](output/pdf/reference-ratios.pdf#page=23). Substantial means any fixed positive probability along a subsequence, with fixed positive split threshold and rank density, one fixed type and error tending to zero. Each draw counts once however many families witness it. Whether this occurs for the allowed entropy-depth populations remains open.

* [Proposition 1 and Theorems 4–5, pages 6–13](output/pdf/aggregate-mass.pdf#page=6) relate the probability to the limiting upper cost $\mathcal C$ in bits per million positions. With $M=m/10^6$, a probability $\eta$ on $\beta M$ ranks at threshold $t$ forces $\mathcal C\ge\eta\beta H_2(t)$. Optimizing the thresholds gives a probability of at least $(\mathcal C/125.15)^2$ for both references to predict hits on the same ranks. The whole-bin miss distribution separates the two original types.
* [Pages 14–19](output/pdf/aggregate-mass.pdf#page=14) require any fixed positive mass to meet more than $2^{1.054358m}$ ordered pairs of bins. With both labels and the placement records fixed, the two references give each available bin a weight proportional to the reciprocal of its original probability. Theorem 9 gives a density criterion on lists with comparable weights.
* [Theorem 10, pages 20–21](output/pdf/aggregate-mass.pdf#page=20) increases the required sets of simultaneous alternatives from $2^{17M}$ to $2^{37.58M}$ partner labels per role while preserving all subset returns. [Page 22](output/pdf/aggregate-mass.pdf#page=22) gives the resulting common gap test at every cut.
* [Proposition 11, page 23](output/pdf/aggregate-mass.pdf#page=23) gives an exact entropy-depth exclusion at $m=52$, $h=49$. Among 111,894,412,704 surviving words with 20 ones in the first 31 positions and 33 overall, a bin holds at most three. Three explicit trajectories attain this maximum. A twelve-word placement is impossible there.
* [Pages 24–25](output/pdf/aggregate-mass.pdf#page=24) measure the local tests on the same three draws at all twelve tested ranks in the four reduced graphs at $h=4$. The positive results at this depth do not transfer to the entropy-depth population.

### Do both ratios hold on the same reference quotients?

[Two ratios at one reference quotient](output/pdf/reference-ratios.pdf) studies [Corollary 15 and equation (41)](output/pdf/global-compatibility.pdf#page=31). The original test weights bins by their share of all misses before the prefix is known. A prefix can miss with certainty and still reach very little of that distribution. The new test uses the bins reached by the prefix and restores the probability of a genuine first split. The uniform vanishing of $\mathcal T/m$ and the uniform ATG bound remain open.

* [Pages 4–7](output/pdf/reference-ratios.pdf#page=4) quantify the obstruction in the sufficient test. With $M=10^{-6}m$ a bin at one key supports at most $2^{250.30M+o(m)}$ shortened reference prefixes. For $L=o(m)$, if populations exist with placement loss at least $(2052.73+\eta)M$ for fixed $\eta>0$, support alone forces the sufficient test to fail on a positive fraction of ranks.
* [Theorems 4–5, pages 8–10](output/pdf/reference-ratios.pdf#page=8) test both ratios and the bin's initial miss probability on the same reached quotients. The resulting split-weighted statistic $P_\rho$ satisfies $R_{\rho^{-3}}\le P_\rho\le R_{\rho^{-1/2}}+\sqrt{\rho}$. [Corollary 10, pages 24–25](output/pdf/reference-ratios.pdf#page=24) gives direct finite bounds in bits.
* [Theorems 7–9, pages 12–22](output/pdf/reference-ratios.pdf#page=12) require a failure to persist across linearly many ranks on the same three draws. A whole reference bin can have vanishing miss probability, or two prefixes at one bin can separate hits from misses. Each of the three bases must support at least $2^{17M}$ alternative keys. Every chosen reference pair must return in more than $2^{800M}$ common bins. At loss at most $2100M$, any 16 labels per reference must return together in over $2^{1800M}$ bins. The bins can depend on the subset.
* [Equation (32), page 23](output/pdf/reference-ratios.pdf#page=23) gives the unresolved weighted count. [Pages 26–30](output/pdf/reference-ratios.pdf#page=26) construct both zero and linear cost with many exact quotients at logarithmic depth on restricted placements. These examples do not settle the entropy-depth count.
* [Pages 31–34](output/pdf/reference-ratios.pdf#page=31) compare all 3,036 directed pairs across four reduced graphs. In one example the two marginal tests pass on 55.3% and 77.2% of the missed mass. Their intersection has only 32.5%.

### Which terminal quotients matter for vanishing?

[Global arithmetic compatibility](output/pdf/global-compatibility.pdf) gives necessary and sufficient conditions for the uniform threshold-limit estimate for $\mathcal T$ at rank two. All sampled placements retain the exact quotient. The reference can have its own bin. The proof leaves open the short withholding regime at entropy depth and the uniform ATG bound.

* [Proposition 1 and Theorem 2, pages 3–8](output/pdf/global-compatibility.pdf#page=3) require a single middle anchor that realizes every signed translation and the common remainder interval. A repeated experiment at one base gives an equivalent probability criterion with the original placement weights.
* [Theorems 3–5 and Corollary 6, pages 9–15](output/pdf/global-compatibility.pdf#page=9) treat partial disclosures. The worst-case low-trit precision to recover a single surviving anchor with fixed ends has leading cost $(2H_2(1/\log_2 3)-1)m$ bits. The example for sharpness does not supply partner keys.
* [Theorems 7 and 9 and the later ranks, pages 16–25](output/pdf/global-compatibility.pdf#page=16) restrict the test to a common surviving population. With $M=10^{-6}m$ each retained split must recur in more than $2^{480M}$ bins with its two labels, ends, changes, reference tuple and three counts fixed. The cutoff exceeds $2^{13800M}$ for $j\ge r/2$.
* [Theorems 12–13, pages 26–29](output/pdf/global-compatibility.pdf#page=26) give a weighted inequality for every choice of quotient sets. Failure requires substantial weight of splits with vanishing weight of competing carries and missed reference hits on those same sets. Equation (38) gives the minimum consecutive low-trit read for the comparison at a fixed price.
* [Proposition 14 and Corollary 15, pages 30–31](output/pdf/global-compatibility.pdf#page=30) prove vanishing for $(r-L)_+=o(m)$. For general $L$ a counterexample must suppress reference misses across almost all the quotients that usually supply them, in the same contexts where the competing carry weight disappears.
* [Pages 32–35](output/pdf/global-compatibility.pdf#page=32) distinguish single-anchor precision at entropy depth from weighted tests in the reduced fourth graph. At $L=4$ the exact comparison needs both trits at price two, only the low trit at price four, and neither trit at price eight.

### Can different bins support different alternative partners?

[Partner choices across bins](output/pdf/varying-partners.pdf) distinguishes choosing different partners from having to change them. The full-depth aggregate probability in [Corollary 14 of the preceding note](output/pdf/quotient-grids.pdf#page=26) remains open. Put $M=10^{-6}m$.

* [Theorems 1 and 3, pages 4–10](output/pdf/varying-partners.pdf#page=4) give exponentially many rows and columns for each digit, with disjoint new shifts across bins, outside exponentially small probability on the tested event. If the second base reveals only $o(m)$ conditional bits about the observed labels, grids with common labels also exist outside vanishing probability.
* [Theorems 4 and 6, pages 11–16](output/pdf/varying-partners.pdf#page=11) require a three-by-three grid to recur in over $2^{90000M}$ bins with both ends and all signed histories of its 27 words. A separate estimate retains the full keys and reference under a bound on early placement loss. [Theorem 7, pages 17–18](output/pdf/varying-partners.pdf#page=17) gives an equivalent four-bin probability test. Each original grid must be repeatable in a distant bin.
* In the [four reduced graphs](output/pdf/varying-partners.pdf#page=19) the matched pools are identical. The new fourth line admits two full three-by-three grids with disjoint alternatives in bins 4 and 8. The verified subevent contributes about $6.68\times10^{-8}$ under the graph's weighted law.
* [Theorem 8 and Corollary 9, pages 23–28](output/pdf/varying-partners.pdf#page=23) give restricted tables at logarithmic depth where local link extrema prevent each chosen replacement from working at the other base. The limiting weight is at least $3.30\times10^{-7}$ for existence and $5.03\times10^{-11}$ for eight sampled alternatives. The construction retains the full fine tail and exact quotient while changing a front piece. It does not satisfy the full-depth hypotheses.

### Can the same rare difference recur at many exact quotients?

[Recurrence at the exact quotient](output/pdf/quotient-grids.pdf) studies [equation (25) on page 29](output/pdf/tree-differences.pdf#page=29) in the full-depth rank-two class. A difference with few realizations at one base can still recur at many other bases. Write $M=10^{-6}m$.

* [Theorem 5, pages 11–12](output/pdf/quotient-grids.pdf#page=11) bounds the aggregate probability on signatures supported in few bins. An eight-bit correlation of genuine shortcut inputs gives a positive saving for eighteen simultaneous continuations at the front cut.
* [Lemmas 6–7 and Theorem 8, pages 13–17](output/pdf/quotient-grids.pdf#page=13) use the exact quotient to count terminal tables and charge the two ends of an anchor together. Except for exponentially small pair probability, more than $2^{525M}$ bins must retain the three keys, reference, both ends of all fifteen words, change data, base size and exact local difference count. This applies within any one chosen event under the original weights.
* [Theorem 9 and Corollary 10, pages 18–20](output/pdf/quotient-grids.pdf#page=18) enforce the counts after repeated deletions and permit resampling the middle while keeping the same difference. The two realizations can be required to differ in more than $30M$ bits in **each** of the fifteen slots.
* [Theorems 11 and 13, pages 21–25](output/pdf/quotient-grids.pdf#page=21) give equivalent probability tests using a single common rank and two different bins. [Corollary 14, page 26](output/pdf/quotient-grids.pdf#page=26) forces complete grids of alternative partners through the observed pair for all four digit choices in both bins. Within each grid, all nonzero ordered differences of the chosen shifts can be made distinct.
* The remaining question is how frequently those grids coexist under the conditional resampling law. Alternative partners can vary between bins. The [finite examples](output/pdf/quotient-grids.pdf#page=27) have both zero and positive contributions. The general estimate $\mathcal T=o(m)$ and the uniform ATG target remain open.

### How often can two packed histories have the same difference?

[Differences of packed trees](output/pdf/tree-differences.pdf) pursues [equation (33) on page 31](output/pdf/rank-trees.pdf#page=31) using the shared probability budget of [Theorem 15](output/pdf/rank-trees.pdf#page=28). Two first continuations use the same base and reference. Write $M=10^{-6}m$.

* [Theorems 1 and 3, pages 5–8](output/pdf/tree-differences.pdf#page=5) bound the mass of every list of differences for two depth-$d$ trees, even when their rank sets differ. Integer collision energy is at most $(3/8)^d$. Equality for a single tree forces its shifts to be all subset sums of fixed steps, up to translation.
* [Theorem 8 and Corollaries 9–10, pages 15–17](output/pdf/tree-differences.pdf#page=15) exclude simultaneous concentration on lists of $N_B 2^{1.606M}$ differences at a base of $N_B$ placements when both pivot scores are at most $1.002M$. A positive part of the earlier low-variation selection must escape those lists on every admissible observation of all three slots.
* [Proposition 11 and Theorem 12, pages 19–21](output/pdf/tree-differences.pdf#page=19) locate the weight of every linear-depth packing inside the high-rank tests and give an equivalent vanishing criterion on two paths.
* [Proposition 13, pages 22–26](output/pdf/tree-differences.pdf#page=22) constructs genuine parity words satisfying the low trits and rank tests while relaxing the common high quotient and original key restrictions. This comparison separates membership from packed weight. The [reduced-depth tables](output/pdf/tree-differences.pdf#page=27) attain the sharp integer energy bound at depth two.
* [Equation (25), page 29](output/pdf/tree-differences.pdf#page=29) leaves the aggregate probability of the many infrequently repeated differences open. Neither the general estimate $\mathcal T=o(m)$ nor the uniform ATG target follows yet.

### Simultaneous recurrence of the six products

[Trees of common ranks](output/pdf/rank-trees.pdf) pursues [equation (35) on page 33](output/pdf/matched-carries.pdf#page=33). A tree takes both digit choices at the same prescribed ranks on every branch. It uses actual pivot times, one first base, one reference and the original weights. Here $M=10^{-6}m$.

* [Theorem 3, pages 6–8](output/pdf/rank-trees.pdf#page=6) proves that the sum is $o(m)$ exactly when discarding comparisons of total probability $o(1)$ leaves only trees of depth $o(m)$.
* [Theorems 5–10, pages 10–19](output/pdf/rank-trees.pdf#page=10) combine the two tables with the distant observations. Under the [selection hypotheses](output/pdf/rank-trees.pdf#page=13) a positive fraction must support more than $2^{.98M}$ rank sets of size $\lfloor .50M\rfloor$ at the same pair of base classes. Each set supports more than $2^{15.42M}$ disjoint trees against more than $2^{15.92M}$ common references. Witnesses may vary between sets. A second family keeps the same witnesses through all subsets of a longer schedule.
* [Theorem 13 and Corollary 14, pages 23–26](output/pdf/rank-trees.pdf#page=23) use the exact quotient to bound the contribution to $\mathcal T$ of split differences that span few independent rows of local links. A bounded number of admissible matrices of rank $o(\sqrt m)$ contributes only $o(m)$.
* [Theorem 15, pages 27–29](output/pdf/rank-trees.pdf#page=27) gives a second equivalent criterion. Pack trees across different schedules without ever using more than the original weight of a comparison. At each sufficiently small fixed $x>0$ the mass packable at depth $\lfloor xM\rfloor$ must tend to zero. The [finite calculations](output/pdf/rank-trees.pdf#page=30) determine the two-rank optimum on 96 reduced-depth tests.
* [Equation (33), page 31](output/pdf/rank-trees.pdf#page=31) gives a sufficient probability estimate for the remaining families with many independent differences. The general estimate $\mathcal T=o(m)$ and the uniform ATG target remain open.

### Matching the two auxiliary histories

[Matching the auxiliary histories](output/pdf/matched-carries.pdf) pursues [equation (33) on page 29](output/pdf/triple-carries.pdf#page=29) using the matching problem in Corollary 13. Here $M=10^{-6}m$ and $P$ is the probability of the selected event in that equation.

* [Theorems 1–3, pages 5–9](output/pdf/matched-carries.pdf#page=5) show that under exact concentration, the information revealed by the other two histories and the entropy left at the joint test sum to the entire eligible pivot entropy. Near exact concentration a uniform bound applies through every shorter test. Vanishing in the threshold limit is equivalent to a sum of six products of weighted counts at each key and rank.
* [Theorem 4 and equation (19), pages 10–13](output/pdf/matched-carries.pdf#page=10) bound the late charge by $3.679M+o(m)$ when the remaining ternary range has $10M$ bits. Under the earlier selection hypotheses this forces at least $24.600PM-o(m)$ of the original charge before that cutoff.
* [Theorem 5, pages 14–22](output/pdf/matched-carries.pdf#page=14) constructs restricted tables of genuine parity words at **logarithmic depth** with $\mathcal T=50M+O(1)$, in any limiting split between the two terms. The construction preserves the quotient at each corner and the signed test. Its long common stretch is impossible at the ATG depth. [Pages 23–24](output/pdf/matched-carries.pdf#page=23) measure partial matching on three finite lines.
* [Theorem 6 and Corollary 7, pages 25–32](output/pdf/matched-carries.pdf#page=25) return to the true depth. With the original total height allowance, the positive part of the minimum prediction gain across 57 disjoint observations must average at least $2.318PM-o(m)$ under the selection hypotheses. With 54 slightly longer blocks, any coupling of the two digit alternatives leaves at least $24.175M-o(m)$ of selected entropy weight on pairs differing in every block.
* [Equation (35), page 33](output/pdf/matched-carries.pdf#page=33) gives the remaining weighted count. The frequency of these simultaneous events, $\mathcal T=o(m)$ at full depth and the uniform ATG bound remain open.

### Three private words reading the same displacement

[Three readings of one terminal gap](output/pdf/triple-carries.pdf) pursues [equation (30) on page 27](output/pdf/separated.pdf#page=27). Put $M=10^{-6}m$. In the rank-two class a partner has three signed remainder gaps $v_i g$. At fixed base the first $r$ ternary digits of $Ag$ recover $g$ and determine the entire partner up to polynomial ambiguity.

* [Lemma 1 and Theorem 2, pages 4–8](output/pdf/triple-carries.pdf#page=4) read digit $j$ at odd rank $j+\operatorname{ord}_3(v_i)$ in each word. If cancellation and carry-only failure are both possible after all three pasts are fixed, each word must exclude the same third digit prescribed by the reference. A product inequality tests concentration after withholding a block on both sides.
* [Theorem 6 and Corollaries 7–8, pages 14–16](output/pdf/triple-carries.pdf#page=14) strengthen the earlier $M-o(m)$ requirement to $28.27M-o(m)$ ambiguous ranks in conditional mean under the same hypotheses. At least $3.27M-o(m)$ ranks must survive all three pasts if the joint variation is at most $3M$. The old pivot variation bound alone does not imply that additional hypothesis.
* [Theorems 10 and 12 and Corollary 13, pages 18–23](output/pdf/triple-carries.pdf#page=18) charge the information revealed early by the other two words and the choices still possible under the simultaneous carry test to one count $\mathcal T$ on the original placements. Under the pivot hypothesis a selection of probability $P$ bounded below with sublinear simultaneous disagreements below $r$ requires $\mathcal T\ge28.27PM-o(m)$ for the thresholds in [equation (33), page 29](output/pdf/triple-carries.pdf#page=29). A uniform upper bound on this count, the large-variation and frequent-disagreement cases, and the full ATG bound remain open.
* [Pages 24–28](output/pdf/triple-carries.pdf#page=24) verify both mechanisms on common terminal faces at reduced depth. At length 52 with $h=4$, the four-rank test at 90% leaves zero observed separated switch weight but positive branch weight in the original graph. This finite result supplies no asymptotic estimate.

### When sign changes cancel and carries fail elsewhere

[Cancellations and carry failures](output/pdf/separated.pdf) follows [equation (26) on page 24](output/pdf/odd-queues.pdf#page=24) under the same independent partner law. A separated comparison has some cancellations and some carry-only failures, with no rank where both the sign term and the digit differ. Write $M=10^{-6}m$.

* [Lemma 1 and Theorems 2–3, pages 5–10](output/pdf/separated.pdf#page=5) distinguish two choices at the first different odd time. An odd shift exchanges cancellation and carry failure against the reference, forcing a simultaneous disagreement between the alternatives. An even shift can hide until a later carry. At the rank-two population budget the probability of needing at most $M$ corrections to the rounded halves of the zero gaps and $.5M$ parity corrections is at most $2^{-1.039M+o(m)}$. The bound also holds for conditional mean corrections.
* [Theorems 4–6, pages 11–17](output/pdf/separated.pdf#page=11) test displaced times at fixed offsets, bound the variation required of signed cancellation patterns and count the forced third comparisons back under the original law. Two independently drawn partners need not share a placement.
* [Lemma 7 and Theorem 8, pages 18–21](output/pdf/separated.pdf#page=18) predict the more likely of cancellation and carry-only failure before exposing the next carry. The probability of no simultaneous disagreement and at least $s$ wrong predictions where both incoming carries have disagreement probability at least one half is at most $(16/17)^s$. Higher trits of a gap can be tested at later ranks.
* [Corollary 9, page 22](output/pdf/separated.pdf#page=22) combines these tests with the exact quotient. [Equations (29)–(30), page 27](output/pdf/separated.pdf#page=27) give the remaining estimate. With few simultaneous disagreements, a family contributing a positive fraction of $m$ must sustain many alternative even shifts, or repeatedly admit both outcomes where at least one carry remains concentrated at every tested delay. The cumulative upper bound and the uniform ATG price remain open.
* [Pages 23–26](output/pdf/separated.pdf#page=23) give two separate experiments. At the entropy depth the scalar census finds 16 separated comparisons in 16 bins through length 34, all with the same two integer link differences. On the length-52 key graph at reduced depth, 992 of 28,310 ordered comparisons separate, with probability 3.50953% under the partner law.

### Can the exact quotient control carry-only failures?

[Odd ranks and carry-only failures](output/pdf/odd-queues.pdf) pursues [equation (20) on page 25](output/pdf/carry-windows.pdf#page=25) at rank two. Sample the first key in proportion to its number of partners, then draw two partners independently with replacement. Choose a uniform original placement for each and use its first unit coordinate throughout. Let $J$ count differences between the sign terms at matched odd ranks. A carry-only failure is a digit disagreement when the sign terms agree.

* [Theorem 1 and Lemma 2, pages 5–12](output/pdf/odd-queues.pdf#page=5) use the exact quotient to recover the same signed gap from each of 19 disjoint parity intervals. A queue tracks the odd positions still awaiting a match. The proof uses the $p$-adic subspace theorem and gives no effective starting length.
* [Theorem 5 and Corollary 6, pages 15–16](output/pdf/odd-queues.pdf#page=15) use the genuine placement counts. At or above the population budget, $\Pr(J\le10M)\le2^{-1.973M+o(m)}$ for $M=10^{-6}m$. Even all the failures on these comparisons contribute only $o(m)$. The same conclusion holds at $20M$ with exponent $0.012M$.
* [Theorem 7 and equation (23), pages 17–18](output/pdf/odd-queues.pdf#page=17) give a second test. If $\mathbb E 16^{-J}\ge 2^{-18M-o(m)}$, a surviving excess needs more than $39.80M$ expected carry-only failures after weighting by $16^{-J}$ and normalizing. Neither the mass assumption nor a matching upper bound is established.
* [The length-27 example and the key experiment, pages 19–22](output/pdf/odd-queues.pdf#page=19) separate two issues. Exact bins at the true entropy depth permit a cancellation followed by a carry-only failure in scalar comparisons. The separate 38-key graph at reduced depth has 7.47 carry-only failures among 10.35 expected failures. Over 97% of its carry-only contribution occurs on comparisons with some sign disagreement.
* [Proposition 8, page 23](output/pdf/odd-queues.pdf#page=23) shows that if all failures at a surviving key are carry-only, each tested circular interval at scale 10 must have more than $23.35M$ ranks where the digit varies but the sign term is fixed across all partners and witnesses.
* [Equation (26), page 24](output/pdf/odd-queues.pdf#page=24) isolates histories with $J>20M$. Many signs can cancel while carries fail elsewhere on the same comparison. This remaining estimate and the uniform ATG price target are open.

### How much disagreement can signed carries prevent?

[Signed carry windows](output/pdf/carry-windows.pdf) pursues [equation (26) on page 25](output/pdf/parity-residence.pdf#page=25). At a first key, two partners are drawn independently, with replacement. Write $M=10^{-6}m$ and compare the ternary digits of $Ag$ from the same two draws throughout.

* [Theorems 2–3, pages 5–8](output/pdf/carry-windows.pdf#page=5) bound cumulative disagreement using trits excluded by all three private positions and, separately, using the expected number of failures before any conditioning. For the initial window at scale 410, at most $1.406M+o(m)$ unconditioned failures in expectation would imply the requested lower bound. This condition is open.
* [Lemmas 4–5 and Theorem 6, pages 10–17](output/pdf/carry-windows.pdf#page=10) extend the $12.583M$ saving to any circular window of the old length, chosen separately at every key. Twenty disjoint windows fit. The proof uses the exact quotient modulo $3^k$ and carries both expansions through all skipped digits. Agreement in an interior window gives a separate test for the same rank-two count.
* [Proposition 9, pages 20–22](output/pdf/carry-windows.pdf#page=20) constructs genuine parity words for which every simultaneous change of sign and carry cancels while the preceding digits agree. Each unequal comparison then fails at the next digit from the carry alone. This example keeps the terminal congruence and omits the full common bin and key tables. In the separate [reduced-depth graph](output/pdf/carry-windows.pdf#page=23) the conditional failure rate at trit 21 ranges from 1.75% to 63.85% as the first tested trit moves from 16 to 21.
* [Equations (19)–(20), page 25](output/pdf/carry-windows.pdf#page=25) state the remaining count and one sufficient signed estimate. At scale 10 every surviving key must average more than $91.30M$ differing trits over the full expansion. No matching upper bound is proved. The uniform ATG price target remains open.

### Does genuine parity force nearby common divisors?

[Parity and divisor proximity](output/pdf/parity-residence.pdf) pursues [equation (22) on page 24](output/pdf/divisor-lists.pdf#page=24) at rank two. Write $M=10^{-6}m$. At a key drawn with weight proportional to its number of partners, draw two partners independently. Let $P_f$ be the probability that their divisors agree or differ by at most $2^{fM}$ after removing factors of two and three from the absolute difference.

* **Lower bounds.** [Theorem 1](output/pdf/parity-residence.pdf#page=4) uses a prediction of the changes in powers of two at the last odd positions. [Theorem 3 and Corollary 4](output/pdf/parity-residence.pdf#page=8) give a second test using the conditional terminal parities. They include the information about the partner revealed by the choice of anchor. Both give sufficient conditions for $P_{410}\ge 2^{-0.825M-o(m)}$.
* **A stronger upper bound.** At a known input offset, the next disagreement reveals the current parity bit whenever the running odd counts differ by an odd number. [Lemma 5](output/pdf/parity-residence.pdf#page=9) proves this for the shortcut map. [Theorem 8](output/pdf/parity-residence.pdf#page=15) uses it to cover $2^{12.583M}$ progressions of length $2^{410M}$ at every key. At this length the weighted collision sum is at most $\mathcal B 2^{-11.975M+o(m)}$, improving to $\mathcal B 2^{-12.583M+o(m)}$ after the stated deletions. [Corollary 9](output/pdf/parity-residence.pdf#page=18) gives restrictions on every remaining key.
* **Signed carries.** [Theorem 11](output/pdf/parity-residence.pdf#page=21) keeps the incoming ternary carry and the parities of the odd-step positions. Condition on agreement through the preceding digits. A sum of conditional digit failure probabilities at most $0.347M+o(m)$ would imply the original lower bound. Even $5.292M+o(m)$ would suffice after the new deletions. The required sum is unproved. [Equations (25)–(26) on page 25](output/pdf/parity-residence.pdf#page=25) give the remaining population estimate and a sufficient test over all steps. The uniform ATG bound remains open.

### How many progressions can capture the common divisors?

[Common divisors across progressions](output/pdf/divisor-lists.pdf) studies [equation (35) on page 31](output/pdf/stride.pdf#page=31) at rank two. Write $M=10^{-6}m$ and $\mathcal B=N_0 2^{\ell+L-552M}$. The statistic $g$ is the greatest common divisor of the three absolute matched gaps.

* **Exponential lists.** [Theorem 1](output/pdf/divisor-lists.pdf#page=5) allows each first key to choose its own $2^{0.825M}$ progressions of $2^{410M}$ terms with steps $2^a3^b$. Even summing the best coverage at every key counts at most $\mathcal B 2^{o(m)}$ pairs. [Page 16](output/pdf/divisor-lists.pdf#page=16) gives 31 combinations of height and length. The proof charges all words in crowded arithmetic blocks before choosing the lists.
* **Collisions across roots.** Draw two partners independently at a key. Test whether $g-g'$ is zero or has absolute value at most $2^{410M}$ after stripping all factors of two and three. [Theorem 2](output/pdf/divisor-lists.pdf#page=5) bounds the sum of these probabilities weighted by partner counts by $\mathcal B 2^{-0.772M+o(m)}$. The partners can have disjoint sets of roots. After discarding pairs that depend heavily on exceptional words, [page 11](output/pdf/divisor-lists.pdf#page=11) improves the saving to $0.825M$.
* **Remaining obstruction.** [Pages 17–20](output/pdf/divisor-lists.pdf#page=17) construct artificial integer digits with the exact quotient and the recurrence tests. Every subcollection satisfies the distribution bounds, yet the total exceeds the budget by a factor $2^{26.90M+o(m)}$. These digits lack genuine parity compatibility. [Equations (21)–(22) on page 24](output/pdf/divisor-lists.pdf#page=24) give the remaining count and a sufficient lower bound on collision probability. The uniform ATG bound remains open.

The proof on [page 25 of the preceding note](output/pdf/stride.pdf#page=25) now verifies the modulus inequality at the window starts, correcting a claim about all cuts. The rates are unchanged.


### Can genuine parity control varying progression steps?

[Varying steps on Collatz lines](output/pdf/stride.pdf) studies [equation (34) on page 31](output/pdf/recurrence.pdf#page=31). Write $M=10^{-6}m$. The new results are at rank two. The full population estimate and the uniform ATG target remain open.

* **A gap test at every loss.** [Theorem 10 and Corollary 12](output/pdf/stride.pdf#page=22) bound all placements where any private cross gap is zero or its absolute value after removing all factors of two and three is at most $2^{412M}$. The proof fixes the first member and compares compatible completions at that same root. For such gaps, 1,018 disjoint parity windows would require more entropy than the allowed mean distance can supply. This applies even to sparse families.
* **A different progression for each key.** [Corollary 13](output/pdf/stride.pdf#page=30) bounds the sum over first keys of the largest count each can put on a progression of $2^{410M}$ terms with step $2^a3^b$. The statistic is the greatest common divisor of the three absolute matched gaps. The choice of progression is inside the sum.
* **One list across bins.** [Theorems 3, 5 and 6](output/pdf/stride.pdf#page=8) use the three private words to recover the common step vector. If the low index digits have near-maximal conditional entropy at the scale on page 5, at most $2^{4618.6M+o(m)}$ vectors suffice outside placements already within budget. For families of size about $2^\ell$ in $2^{\ell+o(m)}$ consecutive terms this proves the population estimate from loss $L=6442M$, or $272M$ when the total height allowance is sublinear.
* **What remains.** [Theorem 9](output/pdf/stride.pdf#page=19) also bounds the mean parity distance possible in a large population. At small loss a short list may consist of very large steps coprime to six. Sparse index sets can also fail the entropy condition. [Page 31](output/pdf/stride.pdf#page=31) states the residual count after the new tests.

### Can all three private histories recur at rank two?

[Simultaneous recurrence at rank two](output/pdf/recurrence.pdf) investigates Corollary 6 on pages 22–23 and equation (28) on page 30 of [Collisions and mixed projections](output/pdf/collision-energy.pdf). Requiring a single literal root to witness every alternative would give a contradiction. Corollary 6 allows the alternatives to have different roots. The general population estimate and uniform ATG bound remain open.

* **Joint restrictions.** Theorem 1 counts unions of actual anchor supports. Write $M=10^{-6}m$ and let $L$ be the loss. An exponential excess at rank two forces more than $2^{1063M+L}$ choices of any one private history, $2^{49009M+L}$ of any two and $2^{99573M+L}$ of all three. These hold on the same set, with the original record, the three matching differences and all remaining histories fixed. Page 6 gives all 255 coordinate tests over admissible bases. With the original basis fixed, page 7 still forces more than $2^{536M+L}$ distinct signed gaps in each private position.
* **Counting the surviving pairs.** Theorem 2 bounds the weighted population on every set of matching differences, using three moments at each rank. At rank two it proves equation (28) for $dL+\Delta\ge44517M$, including $L\ge46863M$, where $d=H_2(1/\log_2 3)$ and $\Delta$ is excess log family size. Pages 16–20 use the binary parity map to count placements with a predictable offset and enough parity disagreements.
* **Genuine words and the comparison.** At length 82 and reduced depth 13, all six matchings repeat at each of 87,808 directed pairs. At the original quotient depth, artificial local links can pass the 255 tests and exceed the budget by a factor $2^{26.90M+o(m)}$. Proposition 7 excludes the fixed-step construction for genuine words. Proposition 9 varies the step across bins and keeps every nonzero gap count small in the comparison. The unresolved count for genuine words is on page 31.

### How often can a matching recur after the joint tests?

[Collisions and mixed projections](output/pdf/collision-energy.pdf) studies equations (25) and (26) on pages 20–21 of [Signed differences across both triples](output/pdf/cross-histories.pdf). It proves additional cases of the population bound in the minimum-weight comparison. The unrestricted count and the uniform ATG bound remain open.

* **Collision energy.** Theorem 1 gives a second moment estimate for the matching in remainder order and a stronger direct count. Write $M=10^{-6}m$, $L=x+y$ for the directed loss, $\beta$ for the early projection loss and $\Delta$ for the excess log family size. At rank two, either $L+\Delta-0.05271\beta\ge44569M$ or $y+\Delta\ge45301M$ suffices. The previous thresholds were $46441M$ and $45961M$. Page 5 gives all three ranks.
* **Varying one history at a time.** Theorem 5 counts placements by projecting nine words chosen from both endpoints. At rank two, Corollary 6 shows that an exponential excess would leave a nonempty set at a fixed basis, record and three signed matching differences. Holding the other seven histories fixed, each shared history must allow more than $2^{1830M+L}$ choices and each first private history more than $2^{267M+L}$. The restrictions hold simultaneously on that set.
* **Six witnesses.** At reduced depth 13 a length-82 example has 216 directed pairs. Every matching repeats at every pair, even though the nine differences taken together distinguish every pair. The joint off-diagonal energy is 5,400. At entropy depth, Lemma 7 excludes a change of signed gap localized to a single short interval. The weighted count still needed is on page 30.

### How often can both endpoints have large completion counts?

[Signed differences across both triples](output/pdf/cross-histories.pdf) addresses equation (24) on page 19 of [Counting stable pairs by their projections](output/pdf/stable-bands.pdf). In the minimum-weight comparison, the two nines share six words. Match their remaining triples in any of six ways and record the three signed differences, piece by piece, together with the five shared differences. Write $M=10^{-6}m$ and let $L$ be the directed loss.

* **Simultaneous tests.** Theorem 3 counts the pairs detected by a single forest on the twelve positions. Each free history can be tested conditionally on earlier ones. This includes edges between the two private triples. Shared edges enter the count only once. Theorem 2 counts the pairs with few repetitions under any matching.
* **A necessary condition for exponential excess.** At rank two almost every pair in such a band would need its matching in remainder order to recur across more than $2^{99573M+L}$ distinct first triples of histories and more than $2^{0.646066m}$ quotient bins. At rank one the thresholds are $2^{49552M+L}$ and $2^{0.596044m}$. Page 9 shows why counting displacement vectors using the conserved equations alone cannot improve their exponents. The open population estimate after the joint tests is equation (26) on page 21.
* **Unconditional bounds.** Proposition 6 covers pairs with active-root loss at least $263.003M$ at either endpoint. With the refined choice of axes the remaining upper bounds on the excess exponent are $263.003M$, $178.606M$ and $79.534M$ in rank order. Independently, Theorem 7 improves the uniform price coefficient to $45.609590$. The target $45$ remains open.

### How many pairs survive in one loss band?

[Counting stable pairs by their projections](output/pdf/stable-bands.pdf) addresses equation (26) on page 26 of [Recurring lists of complete keys](output/pdf/key-lists.pdf). In the minimum-weight comparison put $M=10^{-6}m$. An active root specifies one ordered nine and both changes. Count it once on a given side even when it has many partners.

* **Band count.** Split one side by the rounded loss $t$ in its fraction of active roots. If $F_t$ keys remain in that class, Proposition 1 gives $D_t=F_t 2^{\ell+L-t+o(m)}$ distinct directed pairs. Theorem 5 bounds $F_t$ by counting literal pairs with each signed difference history. All pairs with loss $t\ge264.45M$ at either endpoint meet the required estimate together in their band.
* **Conserved forms.** One can specify eight words at rank one and seven at rank two before choosing the two changes. Balancing these projections when choosing the 20,000 axes lowers the worst upper bounds on the excess exponent to $264.45M$, $178.607M$ and $79.536M$ in rank order. For the original axes the last two bounds are $188.2705M$ and $84.3705M$.
* **Repeated tests.** Theorem 6 on page 16 permits deleting a placement on either side when sufficiently few active placements have the same histories or literal pairs. The test can use a different spanning tree and different moment orders after each deletion. Corollary 8 on page 19 reduces the open estimate to the pairs left after these tests and all the original extension tests run together. Bounding that remaining population uniformly is open.
* **Uniform price.** Independently, Theorem 9 keeps the excess of ones in the suffix of each Fourier block. This improves the certified uniform upper coefficient from $45.609595$ to $45.609594$. It leaves the target $45$ open.

### How many key pairs sustain both exceptional factors?

[Recurring lists of complete keys](output/pdf/key-lists.pdf) studies equation (26) on page 22 of [Joint support of two Collatz keys](output/pdf/joint-support.pdf) in the minimum-weight comparison. Put $M=10^{-6}m$.

* **Distinct pairs.** Theorem 1 on page 6 counts complete key pairs in bands of terminal loss $x=-\log_2 u$, conditional early loss $y=-\log_2 v$ and early projection loss $\beta\le y$. The last loss measures the union of the actual early choices over all terminal cells. At rank two and the lowest family size, the aggregate meets its target on the union of $x+y\ge48728M$, $y\ge45961M$ and $x+y-0.05271\beta\ge46441M$. The rank-one projection estimate uses the second moment of the number of partners at the same projected first nine.
* **Simultaneous recurrence.** Theorem 5 on page 17 tests every sublist for common placements, both at fixed early choices and at fixed terminal cells. Theorem 7 on page 23 requires two groups with every cross-pair in the same loss bands. For example, if a nonvanishing share of an exponential excess has conditional early support at least $2^{-1000M}$ relative to the first key, then 65 complete keys and 201 literal suffixes must recur together in more than $2^{0.010389m}$ bins. The keys can be divided into groups of 32 and 33, with all 1,056 cross-pairs present together. Other loss ranges remain possible.
* **Remaining estimate.** Theorem 8 on page 26 lets the pair and list tests run together to stability. In the new equation (26), $D_*(G')$ counts the distinct surviving pairs in a band of oriented loss $L$. It remains to prove $D_*(G')\le R\,2^{-S+\ell+L-552M+o(m)}$ uniformly. Each surviving pair keeps at least half its original placements and each placement extends using surviving cross-pairs. The largest unconditional exponent gaps remain $269.33M$, $188.2705M$ and $84.3705M$ in rank order. The uniform tensor price coefficient remains $45.609595$.

### How many recurrent patterns pass both key tables?

[Joint support of two Collatz keys](output/pdf/joint-support.pdf) treats equation (22) on page 15 of [Frequency of conserved families](output/pdf/family-frequency.pdf). All the estimates are in the minimum-weight comparison, with $M=10^{-6}m$.

* **Aggregate estimates.** Theorems 3 and 4 bound the sum over pairs with small joint counts relative to the geometric mean of the two separate capacities. One bound fixes both keys, the other also fixes a terminal cell. Apply the terminal deletions separately before intersecting the two tables. Theorem 8 permits repeated removal of pairs failing either test.
* **Fixed records.** A rank-two excess with positive exponential margin would require the same two complete keys and twelve literal suffixes in more than $2^{0.028779m}$ different bins. When the anchor records can vary, the required number exceeds $2^{0.470479m}$ with the same suffixes and all eleven fine histories.
* **Many partners.** Theorem 9 on page 17 tests several disjoint completing triples at one rectangle. With all six base words retained, excess at ranks zero, one and two requires configurations of 18, 24 and 42 words with fixed suffixes and fine differences recurring in more than $2^{0.081748m}$, $2^{0.039579m}$ and $2^{0.002862m}$ bins, respectively. The anchor records can vary. A separate test at rank two keeps 54 words in eighteen triples and permits the six base words to change. The sign calculation on page 18 accounts for the common input bits.
* **What remains.** Equation (26) on page 22 asks for the sum over surviving key pairs of their common terminal fraction times their average early support. The upper exponents at the largest comparison size still exceed the target by $269.33M$, $188.2705M$ and $84.3705M$ in rank order. The uniform price coefficient remains $45.609595$.

### How often can a key support large families?

[Frequency of conserved families](output/pdf/family-frequency.pdf) studies equation (30) on page 27 of [Conserved forms on Collatz rectangles](output/pdf/triple-forms.pdf). A family has rank zero, one or two according to how many independent linear forms of the three relative remainders it fixes. One triple in a partitioned row has at most one rank. A key can participate through different projections or placements.

* **Distinct keys.** In the minimum-weight comparison, let $M=10^{-6}m$. Corollary 6 bounds the number of keys supporting rank $j$ on a $2^{-o(m)}$ fraction of their retained rooted incidences by $R2^{-S-\sigma_j M+o(m)}$, with $(\sigma_0,\sigma_1,\sigma_2)=(282.67,363.7295,467.6295)$. Requiring all three gives the strongest of these bounds. It leaves $84.3705M$ bits to the population target.
* **Repeated translations.** Lemma 3 keeps the carries when a conserved sum lifts to a multiple of $3^k$. It tests the required parity weights jointly on twenty intervals. Theorem 4 shows that an exponential excess at rank zero, one or two would require the same twelve integer links up to translation in more than $2^{0.400148m}$, $2^{0.450168m}$ or $2^{0.501872m}$ distinct bins, respectively. The same pairs also have to pass tests on smaller projections. Equation (22) on page 15 asks for the count of those remaining pairs. The uniform price coefficient stays at $45.609595$.
* **Finite counts.** Before partitioning, a key can have different sets of partners for the three ranks on one rectangle. At reduced depth 13 in the first height-one example on page 18, two of 2,881 keys have partners at all three ranks. Across 42 overlapping tests no three mutually disjoint triples conserve two independent forms under the stated tests, and no four conserve one.

### Which relations can persist between two disjoint triples?

[Conserved forms on Collatz rectangles](output/pdf/triple-forms.pdf) investigates equation (28) on page 28 of [Six words on a rectangle](output/pdf/rectangle-pairs.pdf). The rectangle argument uses the minimum-weight comparison on page 3 and writes $M=10^{-6}m$.

* **Conserved sums.** Theorem 5 splits the triples completing a given six into families with at most two independent fixed linear forms of the relative remainders. In each final family, every triple has disjoint partners making up at least a $1-2^{-0.19M}$ fraction of the family. For these pairs, every tested relation has zero coefficients on the other five words and opposite coefficients on the triples, in the span of the fixed forms. The remainders give equal weighted sums. The corresponding integer link sums agree modulo $3^k$. This holds at all four corners. Corollary 8 gives a simultaneous test on three triples at a lower coefficient cutoff.
* **Cost of reconstruction.** A second independent relation that fixes a word admits fewer possible coefficients. Using all 56 projections, Lemma 4 recovers the covered nines from six words and either three indices of at most $27.75M+o(m)$ bits each or at most two of $41.50M+o(m)$ bits each. Both fit the $83.2795M-O(1)$ margin.
* **Exact integer agreement.** A pair in the reduced-depth example on page 20 preserves two independent differences on 36 rooted rectangles. Page 21 proves why every tested equality in this example lifts to the integers. At general depths Corollary 9 gives exact agreement in smaller families. For planes with large primitive normals this uses a smaller error cutoff.
* **Remaining count.** Equation (30) on page 27 asks how often genuine keys support large families with zero, one or two independent constraints. Proposition 7 gives a model with high entropy of the eight remainder differences, exact terminal division and exact integer agreement on all 56 projections. Its count exceeds the target by $0.0000269m+O(1)$ bits. The model omits the local parity-word conditions.
* **Uniform price.** Theorem 10 independently bounds the order-18 moment using the cumulative rounding excess in sorted lists through depth 257. The uniform price coefficient falls from $45.611168$ to $45.609595$. The coefficient $45$ remains open.

### Which triples can share all four corners?

[Six words on a rectangle](output/pdf/rectangle-pairs.pdf) investigates equation (31) on page 28 of [Seven words across anchors](output/pdf/seven-returns.pdf). The rectangle results use the comparison range on page 4 of the new note.

* **Shared triples.** The 56 choices of six slots containing the anchor can be used together. If each omitted triple meets a prescribed short list for its six and its rectangle, Lemma 3 recovers the nine from six words and just three list indices. Theorem 4 uses this to remove the shared term from a sufficient estimate for the population. The original unmodified second moment remains open.
* **Simultaneous changes.** Lemma 1 bounds the local choices on six early slots and nine later slots with the same entropy budget. Theorem 5 shows that at each corner of every retained grid, one choice of six must have at least $2^{0.00008327m}$ completing triples on every two-axis face through that corner, even after excluding any $2\lfloor 2^{0.00001777m}\rfloor$ extra words per face. The triples may vary with the face.
* **Disjoint triples.** Equation (26) counts common rectangles by intersecting the changes allowed by both keys, with the exact terminal tests applied separately to each key. Theorem 8 excludes pairs in which one extra word can be predicted from the other nine by a short integer relation among remainders or links. Equation (28) on page 28 reduces the population problem to a sum of square roots of the remaining pair counts. It remains open how often the same two triples pass both changes and both terminal tests across the six-word histories.
* **Uniform price.** Theorem 9 uses a high-digit bias of $0.59805$ in the order-18 estimate. Accounting for both the correlation moment and the cost of recovering counts lowers the uniform coefficient from $45.612513$ to $45.611168$. The target $45$ remains open.

### How often can a seven-word set recur across anchors?

[Seven words across anchors](output/pdf/seven-returns.pdf) takes up equation (25) on page 23 of [Common choices on complete grids](output/pdf/grid-capacity.pdf).

* **Exact joint test.** Seven literal words determine their bin. A translated copy keeps six vectors of signed differences. Theorem 1 gives all placements for a proposed anchor and mate by intersecting their individual lists and repeating the terminal deletions. Equations (5)–(7) bound both the number of anchors and the number of ordered extensions using common placements. Equation (10) shows where this test enters the earlier argument. The original sum in (25) allows additional local completions.
* **When a mate is always available.** If a mate fits every local list of the seven and its signed label lies between their extremes, adding it to any distinct anchor preserves all the tables, the score and the size band. Page 26 gives the proof and a finite example. In 54 tests of the first three histories the joint tests left the number of ordered repeats of distinct anchors unchanged even when they removed many pairs.
* **Simultaneous recurrence.** Theorems 2 and 3 bound the keys discarded when a seven-slot history occurs too rarely. In the comparison range on page 15, each of the 36 projections of every remaining nine must occur in more than $2^{0.6469171m}$ bins. On each of 100 disjoint sets of early pieces, each projection can move to more than $2^{0.0011242m}$ bins with its exterior fixed. The completing pair may change.
* **What remains.** At the upper comparison bin size, even one extension per literal seven leaves a gap of $0.0000269m$ bits in the size estimate. Theorem 5 instead fixes six slots. On every retained rectangle they must have more than $2^{0.00001375m}$ different completing triples that move through all four corners. Two such triples can share a seventh word or be disjoint. Equation (31) on page 28 gives a sufficient bound on the sum of both counts, and (32) gives a version by degree that is equivalent for the retained population. Both remain open.
* **Uniform price.** Independently, Theorem 7 separates valuation classes earlier in the order-18 rank estimate. This lowers the uniform coefficient from $45.612872$ to $45.612513$ over the full weight range.

### How many keys can share complete grids?

[Common choices on complete grids](output/pdf/grid-capacity.pdf) addresses equation (22) on page 20 of [Pairs across comparable bins](output/pdf/bin-returns.pdf).

* **An obstruction to the earlier test.** In the comparison range on page 6, even one surviving key would force the maximum in the earlier equation (21) above its proposed bound. For side length two the sum would be at least $2^{1.696m-o(m)}$ against a proposed upper rate below $1.005$. The construction uses one large axis and allows different completions of a pair on different slices. It does not contradict the desired count of keys.
* **Simultaneous changes.** Instead choose 2,000 axes balancing both the choices for the full nine and the cost of changing just the anchor. After charging the discarded keys, every two-dimensional face in a retained grid must carry at least $2^{0.00004009m}$ other words through all four corners, and every three-dimensional face must carry at least $2^{0.00001489m}$. These constants use the stated comparison range. All corners keep the exact quotient test.
* **An aggregate upper bound.** Theorems 6 and 7 count seven-word completions by revealing one change at a time. The recursion can discard the largest child counts and test the remaining choices. Equation (19) on page 15 bounds the number of keys after repeated removals. Proposition 8 keeps the identities of the same seven words throughout the local tests.
* **The gap.** Equation (25) on page 23 asks for the sum of the resulting completion counts on pairs that recur sufficiently often. A pair can still support local changes without the resulting key meeting every size and terminal requirement. This sufficient estimate and the full population bound remain open.
* **Uniform price.** Theorem 9 replaces a first moment of the group sizes by a fourth moment, improving the uniform coefficient from $45.61290$ to $45.612872$ independently of the grid estimate.

### How often can a pair history recur across bins?

[Pairs across comparable bins](output/pdf/bin-returns.pdf) takes up equation (24) on page 20 of [Seven remaining words](output/pdf/pair-transfer.pdf). Proposition 10 allows us to work with bins containing more than $2^{b-1}$ and at most $2^b$ words each.

* **An aggregate bound.** For each signed history $H$ let $q_{Hz}$ count ordered pairs in bin $z$ and $P(H)$ count the full local product of pairs. Theorem 3 bounds the cost of repeatedly removing words with few recurring partners. Theorem 4 then bounds the number of keys using $\sum_H\sum_{z\ne z'}q_{Hz}q_{Hz'}/P(H)$ when $S_2+r-8b\ge 1$. Equation (11) on page 9 gives a sufficient upper bound on this sum. For smaller $S_2+r-8b$ one can include equal bins.
* **A joint constraint.** At $q=0$, $v=0.001276m$, $w=v+O(1)$ and $b\le0.00012515m+O(1)$ under the profile budgets on page 14, each remaining pair history must occur in more than $2^{0.89911m}$ bins. Theorem 8 gives 2,000 disjoint sets of pieces. On any union of $j$ sets, the same nine words can change together in more than $2^{0.000027jm}$ bins with their key fixed. The proof preserves the exact terminal quotient test. Equation (21) on page 17 gives a second sufficient test counting pairs on complete grids of such bins.
* **The remaining count.** Equation (22) on page 20 is equivalent to the earlier counting problem after these removals. We still need to bound how many keys can share the required destinations. Neither sufficient test has been established in general.
* **Uniform price.** Separately, Theorem 11 groups shifts using three pieces with nearly equal numbers of odd steps. This improves the uniform price coefficient from $45.61559$ to $45.61290$ over the full weight range.

### How far does the capped estimate transfer?

[Seven remaining words](output/pdf/pair-transfer.pdf) studies equation (29) on page 22 of [Counting large histories](output/pdf/terminal-cores.pdf). At minimum weight, $F_q(v)$ counts cells of arithmetic nines whose adjusted log size exceeds the nominal $S$ by at least $v$. Each cell fixes the integer link differences and the renewal records of the anchor. Its table includes the exact terminal quotient and the repeated terminal tests. No bin cap applies.

* **All cells.** Theorem 2 and Corollary 3 combine two entropy bounds on the same integer history with a ninth moment. At $q=0$ this proves (29) through $v=0.00103373m$, extending the earlier $0.00102566m$. Equation (10) gives the bound for fixed $q\ge0$.
* **The transfer.** For each of the 36 pairs divide the number of current nines at its history by the number of pairs in its local product. Test the product of these averages on a spanning tree. Theorems 5–6 allow different trees and arbitrarily many rounds of removal. Theorem 8 lets individual nines use the degree of the actual pair on some edges. It suffices to remove a fixed positive fraction of a cell this way.
* **The gap.** At $v=0.001276m$ and $q=0$, the unrestricted saving in the exponent relative to $R\,2^{-S}$ is at least $0.00009056m$ up to sublinear errors. The transferred saving at allowance $0.00012640m$ is $0.00027613m$ for cells covered by the test. The square needs $0.000552m$.
* **The remaining count.** Equation (24) on page 20 is equivalent to (29). It counts the keys retaining over half their original table after the local, pair and word tests at the allowance required by the square. Proposition 10 lets one work with bins of comparable sizes. In a violation the same keys must recur across many such bins with large pair completion counts.
* **The independent price estimate.** Pages 27–28 change the binary laws in the shift and rank estimates and give the uniform price coefficient $45.61559$, down from $45.61561$. The target coefficient $45$ remains open.

### How many large histories pass the repeated terminal tests?

[Counting large histories](output/pdf/terminal-cores.pdf) studies equation (22) on page 21 of [Weak shifts on one history](output/pdf/window-fibers.pdf). A cell fixes the integer differences of the nine words on every piece and the renewal records of the anchor. Write $2^S$ for its nominal size.

* **Repeated tests.** Pages 5–7 give the exact surviving set for any allowance. For terminal intervals at least half a bin wide, a surviving set contains enough choices to force a fully compatible Cartesian product up to sublinear losses in the log size and the threshold. Page 25 shows why the threshold loss matters.
* **The arithmetic square.** Theorem 3 bounds completions of a projection onto separated intervals using one signed difference through all the gaps. A tree of eight pairs gives extra savings for crowded low labels. At $q=0$, Theorem 6 bounds the contribution to (22) from all cells with at most $2^{S+0.00102566m}$ arithmetic choices after the tests. Page 15 gives a weighted test for general $q$.
* **The capped count.** Equation (26) on page 20 bounds the number of large cells simultaneously. Cells with at least $2^{S+0.001276m}$ selected tuples number at most $R\,2^{-S-0.000276m+o(m)}$ per profile and type. All smaller cells together meet the capped first-moment target. The proof uses binary offset entropy on overlapping intervals and the seventh moment from [Anchor probabilities](output/pdf/anchor-probabilities.pdf). It also applies to histories alone after recomputing $S$ without the records.
* **What remains.** Equation (28) on page 21 asks whether the arithmetic populations of the remaining cells can sum to more than $R\,2^{0.001m+o(m)}$. This sufficient test concerns the capped minimum-weight problem. Equation (29) on page 22 gives an equivalent population test for the enlarged square in the earlier (22). That square and the uniform price target are both open.
* **Independent price bound.** Pages 26–28 retain the full 23-step delay in the ternary fourth-moment recurrence. This improves the price coefficient from $45.61574$ to $45.61561$ for the unit equilateral placement and $1/\log_2 3\le k/m\le0.636$. The upper-address count across all weights also improves.

### What can 20,000 windows control on one history?

[Weak shifts on one history](output/pdf/window-fibers.pdf) takes up equation (18) on page 20 of [Synchronized intervals](output/pdf/renewal-intervals.pdf). A single integer shift translates all nine links, and the same eight local differences must hold in every interval. The question concerns the capped count at minimum weight.

* **The original count.** Page 18 bounds the contribution of pairs whose shift can be predicted within the target of about $0.10474m$ bits, including the cost of specifying the destination outside the chosen intervals. A predictor can alternate between low binary digits from the left and low ternary digits from the right. It pays for the possible extra lifts at each ternary step.
* **A necessary condition for a violation.** Pages 5–9 use completions of one partner to count the possible exteriors of a nine. The formal anchor predicts one of three neighboring bins, including wraparound. After deletions that preserve a violation of the tuple count, almost every pair in each remaining cell changes intervals covering more than 98.2% of the steps. The smooth divisor cutoff falls from $2^{0.81m}$ to $2^{0.018m}$. The deletions can change the original second moment.
* **Simultaneous alternatives.** Without hypothesis (17) of the earlier note, almost every remaining weak pair has at least 20,000 short windows with joint replacements on the same history. Both endpoints can move, and their common renewal record can change. Fixing the source and record still permits at least $2^{0.0000014m}$ weak shifts per window in 4,500 longer windows. Under (17) this last conclusion holds in 20,000 short windows. Releasing all the windows constructed in the earlier Theorem 13 together gives at least $2^{0.05199875m}$ distinct weak shifts under that hypothesis.
* **Releasing the windows together.** Even without (17), fixing the source, the record and the destination outside any 20,000 of the 23,700 short windows leaves at least $2^{0.0802m}$ distinct weak shifts for every pair retained by Theorem 7. Releasing the entire grid gives at least $2^{0.0968m}$. A prescribed pattern of binary shift digits on the smaller union has probability at most $2^{-0.0802m}$ for a uniform destination in the refined cell.
* **The remaining count.** Equation (22) on page 21 gives a sufficient weighted sum over histories and exact terminal choices. Each tail is tested on every subset of its intervals with the rest of the tail held fixed. The test repeats after each deletion. Large cells could still spread their mass over many weak shifts. Pages 22–23 give an example with genuine links and many shifts that fails the common-bin test. Equation (18) and the uniform price target remain open.

### How many weak translations survive synchronized renewal positions?

[Synchronized intervals](output/pdf/renewal-intervals.pdf) investigates equation (25) on page 19 of [Translation entropy](output/pdf/translation-entropy.pdf). The two anchors agree on every fourth odd position. A copy must translate all nine integer links by a common amount and pass the original selection. This is the minimum-weight window with the bin cap of [Anchor probabilities](output/pdf/anchor-probabilities.pdf).

* **The original pair count.** In each group of size $n\ge 2^{0.1m}$, the weak shifts still account for $(1-2^{-\Omega(m)})n^2$ ordered pairs. Changes confined to at most $0.00828m$ groups of four gaps, scattered anywhere, contribute below the target.
* **Runs and scattered changes.** After deleting atypical words at a quantified cost to the first moment, Theorem 3 bounds changes in up to $10\lceil\sqrt m\rceil+100$ runs covering $0.197m$ steps, or up to $0.01047m$ scattered groups. Equation (7) covers mixtures. These additional deletions need not preserve the original second moment.
* **The same arithmetic throughout.** At a fixed lift and refined profile there are at most $2^{0.00416m+o(m)}$ histories of local integer differences. A violation would force $2^{0.0788m}$ selected copies in distinct bins with both ends and the whole history fixed. Independent middle replacements keep the exact bin test. They may fail selection. Theorem 13 gives a further requirement of 20,000 disjoint windows of selected alternatives under the separate higher-bin hypothesis (17).
* **What remains open.** Equation (18) on page 20 asks how many large selected groups can sustain widespread weak translations. The sufficient rate at equal histories is about $0.10474m$ bits per source. The full uniform ATG bound remains open.

### How much recurrence can concentrate on the same shifts?

[Translation entropy](output/pdf/translation-entropy.pdf) studies equation (14) on page 17 of [Anchor probabilities](output/pdf/anchor-probabilities.pdf). Sample a retained ordered nine uniformly. Choose a second one uniformly with the same eight integer differences from its anchor. A single integer $t$ must carry all nine links to their destinations. Both tuples pass their own exact quotient and score tests.

* **The new divisibility cutoff** is $2^{v_2(t)}3^{v_3(t)}<2^{0.29m}$ in place of $2^{0.45m}$. In a violation, shifts outside this range have exponentially small probability. Pages 10–13 split the unfixed middle into fourteen intervals. Using suffix links allows the nine weights to differ at every new cut.
* **A binary borrow increases entropy.** After the stated deletions, a lift with $n$ copies has modular additive energy at most $n^3 2^{-0.000016m}$. Any prescribed list of at most $n2^{0.000012m}$ shifts at that lift has exponentially small conditional probability. Pages 4–9 combine the common translation identity with estimates on geometric gaps and adjacent carries.
* **The remaining concentration has a scale test.** Fix the source's record of every fourth odd step. At depths $b\ge0.96m$, equation (23) controls shifts preserving its projected distribution. At intermediate depths Shmerkin's inverse theorem forces a restricted branching pattern if sufficiently many shifts preserve high overlap. The near equality hypothesis is essential.
* **Two sufficient estimates remain open.** Equation (24) on page 18 asks for an upper bound on the number of pairs surviving these tests. Equation (25) on page 19 instead conditions both anchors on the same record of every fourth odd step and changes the exponent. Many weak overlaps could pass the score tests together. The results concern the minimum-weight window and leave the uniform price bound unchanged.

### Which papers address recurrence in equation (14)?

[Reading Equation (14)](output/pdf/reading-equation-14.pdf) gives seven journal references with specific results to read. Pages 3–5 apply the higher-energy identities of Shkredov and Schoen–Shkredov to the retained tuples in [Anchor probabilities](output/pdf/anchor-probabilities.pdf), page 17.

Two ordered tuples with equal integer link differences are translates of one another. Count the translations keeping the selection on both tuples. For $N$ retained tuples, write $E$ for the number of ordered pairs in different bins related by a nonzero translation $t$ with $2^{v_2(t)}3^{v_3(t)}<2^{0.45m}$. The other translations contribute too little to explain a violation at minimum weight. Proving $E/N\le 2^{h-8J+0.001m+o(m)}$ for the nonempty families would suffice. This estimate remains open.

### Does the bend near rank 220 indicate a phase transition?

[Anchor probabilities](output/pdf/anchor-probabilities.pdf) investigates the chart on page 22 and the weighted inequality on page 23 of [Recurring signed differences](output/pdf/recurring-differences.pdf).

* **The two largest jumps** occur at ranks 216 to 217 and 217 to 218, from 6.101 to 6.513 to 6.920 million. The horizontal axis sorts different patterns. A single anchor at rank 218 contributes 1.183 million. Its nine odd counts all exceed 14. Requiring each count to equal 14 makes all eight highest ratios exactly 2. Pages 2–4 also vary the tilt while keeping the patterns fixed. The finite maximum switches from 214 to 220 near 0.50160879 and from 220 to 218 near 0.63465199. A phase transition with increasing word length remains unproved.
* **The joint probability** of the nine weight tests, survival and exact quotient lies between $1.902\cdot10^{-7}$ and $7.387\cdot10^{-7}$ for this reduced-depth experiment. The terminal equality rejects none of the 935 survivors here. In a separate example on page 8 it leaves four of eight, three of which meet the bin condition. Theorems 2–3 give a short terminal test at minimum weight and a probability bound that sums over histories with the same integer lift.
* **Bin agreement** is checked on page 11 using one residue of the anchor. Only the last two of the twenty blocks contribute for sufficiently large lengths in the minimum-weight regime.
* **The remaining count** is equation (14) on page 17. For total height drop at most $0.0001m$, Theorem 5 handles adjusted log scores through $0.001332m$, up from the earlier raw cutoff $0.001296m$. The score includes the nine-input probability loss and a contribution from eight pairs on a spanning tree. In a violation, almost every tuple in this range must have a pattern recurring in at least $2^{h-8J+0.001215m+(7/13)L_{\rm tree}}$ bins. Page 17 gives a necessary lower bound on the product of the nine-input probability and eight pair probabilities for every tree. Controlling the remaining high scores and large effective drops is open.
* **The price estimate** on page 18 keeps the exact first weight in the sum of row counts over shift classes. This independently improves the coefficient from 45.61582 to 45.61574 for the stated tensor and weight range. The target coefficient is 45.

### What would a counterexample look like?

[Recurring signed differences](output/pdf/recurring-differences.pdf) continues [equation (25) on page 23](output/pdf/bin-populations.pdf). It distinguishes a positive Collatz counterexample from a failure of the auxiliary bin bound. A failure of that bound would leave the ATG price question open.

* **Orbits.** A counterexample exists exactly when some fixed integer $u\ge2$ has $T^t(u)\ge u$ for all $t\ge1$ under the shortcut map. Pages 2 and 24 give separate tests for cycles and divergence, and an integer interval for each parity prefix. The [finite scan](data/first_descent.csv) excludes every start below $2^{26}$ other than 1 by strict descent. An upper bound on the link at a first multiplicative drop forces a least counterexample to survive symbolically for at least 24,726 steps.
* **Bins.** In the full range, one can equivalently count terminal residues with multiplicity. At minimum weight and $0.000125m<s\le0.00012515m$, Theorem 3 gives a necessary and sufficient test for failure with a fixed exponential margin along a sequence of lengths. Keep words participating in nine-word replacements at four corners. Count fresh tuples of nine such words in one bin. Each word may have its own replacement witnesses. This recovers the entire exponent of a violation.
* **Equation (25).** On a sufficient subcollection of roots, all 36 pairs at each corner must have log correlation above $0.000105m$ on every compatible partition of bounded size. Theorem 4 bounds the logarithm of the normalized weighted sum by $\mathcal I-0.00189159m+o(m)$, where $\mathcal I$ sums the entropy deficits of the block offsets and subtracts the deficit of the signed gaps. Page 8 removes one block at a time from the score. For the split at $J$, a remaining score of at most $0.00090847m$ on the maximizing representatives suffices regardless of height. Page 17 gives a test using counts alone. With summed future height drops $D_*\le0.00001m$ at the nineteen cuts, this proves the required estimate for the part with log score at most $0.001095m$.
* **Counting genuine anchors.** Theorem 5 uses the actual inputs to raise the score cutoff to $0.001296m$ for $D_*\le0.0001m$. In a violating profile with these drops, all but an exponentially small fraction of the tuples would lie on at most $2^{8J-0.000305m}$ signed patterns. Each must occur in at least $2^{h-8J+0.001179m-o(m)}$ different bins. Page 20 also bounds the count when the same difference produces many local offsets. Page 23 gives the remaining weighted count with exact anchor probabilities. Highly recurrent patterns with larger scores and profiles with large effective drops remain open.

### How many bins can support the same local structure?

[How many bins can recur?](output/pdf/bin-populations.pdf) continues [equation (31) on page 33](output/pdf/scattered-bins.pdf). With $2^s$ selected words per bin, write $b=\log_2(R/|\mathcal E|)$ for a set of bins $\mathcal E$. Each ordered nine-tuple in one bin has a pattern of eight signed low-label differences from the first word. The new bounds count all starting bins together, including bins that realize different patterns.

* **Any set of bins.** Theorem 4 gives $b\ge s+\max(0,0.10(s-0.32311J),s-0.44075J)-o(m)$, with more bounds on page 14. At minimum weight there is a gain for $s>0.21432J$ by a linear margin. At $s=J/2$ the bound is $b\ge0.5825J-o(m)$ uniformly and $b\ge0.6444875J-o(m)$ at minimum weight.
* **The same nine hits.** Under a violation at minimum weight and $0.000125m<s\le0.00012515m$, Theorem 2 forces a single nine-tuple at each of many starting bins to reach at least $2^{0.1428s-o(m)}$ distinct fourth bins. Both signed label differences and exact link differences survive the moves. All four corners must have high binary correlations on every compatible partition of bounded size. Each of the 36 pairs must also pass a separate test at each corner. Theorem 3 counts the bins using the multiplicity of each pattern. Page 13 gives the additional concentration forced when the total height drop at the cuts is small.
* **One occurrence is enough for a second test.** At minimum weight at most $R\,2^{-0.006m+o(m)}$ bins contain even one nine-tuple with mean pairwise Hamming distance at least $0.493m$. Theorem 5 sharpens this using the distribution of the nine signs in a column. Theorem 6 gives a separate upper-level bound using later bits.
* **Remaining issue.** The weighted sum on page 23 is sufficient near the lower cutoff. It requires control of the binary correlations at the signed differences that actually support simultaneous replacements. The unrestricted count and the target $45m+o(m)$ remain open.

### Scattered high-multiplicity bins and equation (33) on page 30

[Scattered Collatz bins](output/pdf/scattered-bins.pdf) studies the count left in [Collatz links and high digits](output/pdf/link-windows.pdf). In one profile let $\mathcal E$ be any set of full bins with at least $2^s$ genuine hits, $R$ the number of bins and $b=\log_2(R/|\mathcal E|)$. The question is whether $2^{9s}|\mathcal E|\le R\,2^{0.001m+o(m)}$. **The estimate holds under new tests on the differences between the bins. The unrestricted estimate remains open.**

* **Scattered sets.** Replacing a block of $9s$ bits moves a bin along a rounded arithmetic progression. Theorem 1 proves the count if, in each direction, the mean number of neighbors is at most $2^{0.32s+o(m)}$ times the reference count in (5). At minimum weight one final direction and a factor $2^{0.54s+o(m)}$ suffice. This excludes the random comparison from Proposition 16 of the previous note with probability tending to one.
* **Holding the entire tail fixed.** Through $s=0.00025m$, a possible violation must also have many neighbors within low classes. Theorem 11 changes the prefix while preserving the exact tail and its low label. Proposition 12 constructs a set with many neighbors in the final direction that passes the earlier aggregate tests. The fixed-tail argument proves the requested bound for every genuine subset at the indicated level.
* **Two prefixes and two tails.** Theorem 13 counts rectangles where all four pairings lie in distinct heavy bins. Under a possible violation in this lower range, Proposition 14 keeps at least half the chosen hits and forces many such rectangles at every retained word, simultaneously at every applicable length. At minimum weight through $s=0.0001253m$, Corollary 15 forces the same nine words in each retained bin to admit at least $2^{0.292s-o(m)}$ common changes of both pieces. The nine may depend on the bin.
* **The longer comparison.** Theorem 7 follows a pair of labels for up to nine blocks. Theorem 9 shows that any permitted union of translates in the earlier construction beginning at $0.790m$ captures less than a $2^{-0.000058m}$ fraction of the true middle words with uniformly sublinear heights. Without that height restriction the fraction is below $2^{-0.000003m}$ for families of the stated size.
* **The remaining count.** Equation (31) on page 33 asks for the mass of collections that support all these simultaneous incidences. The proof gives lower bounds on their local multiplicities in a hypothetical violation. An upper bound on how many bins can support them together is missing. The uniform ATG price stays at $45.61582m+o(m)$.

### High-digit clustering and equation (23) on page 24

[Collatz links and high digits](output/pdf/link-windows.pdf) studies the genuine prefix and tail counts in [Prefixes with a common completion set](output/pdf/fixed-completions.pdf). The original bin $z'$ fixes all but the low $j$ trits of the residue $y$. Write $J=\log_2(3^j)+O(1)$. The proposed ninth-moment estimate **remains open**.

* **A bound in every bin.** Trümper’s [link formula](https://doi.org/10.1155/2014/756917) recovers the starting integer from $y$ up to $O(m)$ integer corrections. Theorem 2 tests about $4J/3$ initial parities along this one sequence. It proves $\max F<2^{0.933509J}$ for all sufficiently large $m$, with no late-height condition. The same proof permits prescribed prefixes and progressions of low labels. Proposition 11 gives a proof of Trümper’s Conjecture 5 in its stated variables, which omit the trailing divisions.
* **Genuine middle words.** Theorem 7 bounds the mass on a set of shifts by the size of its sum with an explicit list of rounded multiples. In the short-block construction of the previous note, any union of the indicated number of translates captures less than a $2^{-0.000065m}$ fraction of the true middle product. For the modified rule to capture half, the adjacent exchange identity must fail at more than $0.000005m$ distinct positions. The later [Theorem 9 on scattered bins](output/pdf/scattered-bins.pdf) covers the longer construction with the cut at $0.790m$.
* **Joint digit tests.** Theorem 13 bounds the ninth moment of means for up to $0.054m$ selected trits uniformly and $0.082m$ at minimum weight under the gap condition on page 22. The second-moment test permits gaps as short as the groups of trits tested, up to half the total weight.
* **Full bin labels.** Theorem 15 bounds equal sums of triples without averaging over digits. For example, when the heavy bins lie in a progression of length at most a fixed multiple of their number, the requested count holds through $s=0.000128m$. Total mass alone reaches $0.000125m$.
* **The gap.** Proposition 16 gives an abstract table with ninth moment per bin $2^{0.0016m+o(m)}$ that passes the aggregate tests. This table has no assigned Collatz words. Equation (33) on page 30 asks for the count after deleting the controlled sets. It must use the actual simultaneous prefix hits on translates of the true tail set. Independently, Theorem 14 improves the uniform ATG price from $45.61914m+o(m)$ to $45.61582m+o(m)$.

### Many prefixes in one translate and equation (43) on page 27

[Prefixes with a common completion set](output/pdf/fixed-completions.pdf) studies the count in [Translations at one anchor](output/pdf/anchor-translations.pdf). For each group the legal middle words and suffixes give a single set $\mathcal H$. The count $Q_z$ records how many initial words hit $z-\mathcal H$, and $B_s$ counts the shifts with $Q_z\ge 2^s$. The goal is $2^{9s}B_s\le R\,2^{0.001m+o(m)}$.

* **Full bins.** Theorem 5 proves this for $s\ge0.94993J$, improving the earlier cutoff $0.94995J$. It samples 3,000 words in the same bin and bounds the conditional entropy of the common sign reversal at each later bit. Total mass handles $8s\le0.001m$.
* **Selected ternary digits.** Theorem 1 proves the ninth-moment target for the conditional means on classes specified by a bounded number of digit runs totaling at most $\lfloor j/3\rfloor$ digits. For runs with the gaps in (11), this extends to $0.019m$ digits uniformly and $0.060m$ at minimum weight. Corollary 4 bounds individual bins by $2^{0.93371J+o(m)}$ for the words whose height at one specified late cut is at most the final height.
* **Why the arithmetic matters.** Theorem 6 changes the local constant on a block shorter than $0.003m$. The modified rule still gives one completion set for every initial word in a product family. It preserves the true suffix arithmetic and the lift interval, yet violates (43) at intermediate levels. Pages 20–21 show that one can pass even the separated projections. These are comparisons with a different middle rule.
* **The remaining count.** Equation (23) on page 24 asks how many shifts of the true tail set have many prefix hits after enforcing the low digits. The target remains open on the intermediate levels. Theorem 9 independently improves the uniform ATG price bound from $45.62603m+o(m)$ to $45.61914m+o(m)$ by retaining the first weight through the address estimate and using the order-18 rate at depth 236.

### Simultaneous middle words and equation (52) on page 31

[Translations at one anchor](output/pdf/anchor-translations.pdf) studies Theorem 12 of [Compatible suffixes](output/pdf/compatible-suffixes.pdf). The count in (52) asks how many anchor words admit at least $2^s$ successful translations from the allowed list. **The highest levels are controlled. The intermediate levels and the proposed ATG bound remain open.**

* **One anchor, many partners.** After the first $J$ bits of the anchor, each sampled partner's first $J$ parities determine its signed label up to subexponential ambiguity. At every later bit the two choices give complementary vectors of partner parities. Theorems 1–2 use this to bound $2^{8s}F_s$ by $(N/L)2^{-0.1J+o(m)}$ for $s\ge0.94995J$, just below the elementary ceiling $s\le0.94995553J+o(m)$. The cutoff falls to $0.931J$ for 19 full windows with cumulative starting excess at most $0.03J$. A separate hypothesis on the divergence of the partners' bit frequencies suffices at $0.84J$ uniformly and $0.72J$ at minimum weight.
* **What the arithmetic forces.** Theorem 7 compares the signed moment with the ninth moment of one convolution per suffix length. Theorem 8 turns short modular relations between the suffix translations into two integer equalities. Proposition 9 gives a local formulation with integer shifts. All spacing estimates are asymptotic.
* **Why the middle must be fixed.** Theorem 11 changes the constants on less than $0.003m$ intervening steps, allowing them to depend on the preceding word. It preserves the first $\lfloor0.947m\rfloor$ steps, the suffix arithmetic, the true lift interval and the terminal quotient test. In this modified model $\log_2(\widetilde M/N)>0.00118m$ eventually. For true Collatz words every initial word uses the same set of completions. The remaining count is **equation (43) on page 27**, with a unique completion at each hit.
* **Separate estimates.** Theorems 12–13 give $\log_2(1+M/N)\le5.84262J+o(m)$ uniformly and $5.69351J+o(m)$ at minimum weight, where $\log_2 T_9(h)\le1.23489m+o(m)$. The price calculation gives $\log_2\sum_z r_z^{18}\le17.392865m+o(m)$, $\log_2\Lambda\le30.417350m+o(m)$ and $\mathcal P\le45.62603m+o(m)$.

### Compatible suffixes and equation (36) on page 23

[Compatible suffixes](output/pdf/compatible-suffixes.pdf) follows the refined count in [Quotient forecasts](output/pdf/quotient-forecasts.pdf). **Suffix compatibility and the exact terminal quotient can be enforced together. The uniform counting bound remains open.**

* **One word across all cuts.** At cut $t$ with $r$ remaining ones, a legal suffix passing the ternary tag gives an endpoint error divisible by $2^t3^r$. Theorem 1 shows how much binary overlap forces equality as integers. Corollary 2 combines tests on one word. At the 41-step address in Section 7, thirteen indices pass three separate tests. Exactly nine have a common word.
* **The same nine lifts.** Theorem 6 gives an equivalent estimate on the grid of moduli $2^i3^j$. Theorem 7 permits the next digit to depend on previously revealed information. Corollaries 8–9 force positive gains across many resolutions on each retained tuple. Theorem 10 shows why allowing even a small fraction of the indices outside the specified interval can spoil the count.
* **Where the arithmetic enters.** Above $J+\epsilon m$ bits of combined resolution with at least one binary digit, the two ends of a word determine at most one signed difference from the anchor in the allowed list. Theorems 11–12 use this to count translated middle words, keeping the exact common anchor in (43). **Equation (52) on page 31** states the counting estimate studied in the next note. It asks how many anchor words can have many legal translations at once.
* **Certified estimates.** Theorem 14 gives $\log_2(1+M/N)\le5.84858J+o(m)$ uniformly and $5.69942J+o(m)$ at minimum weight, where $\log_2 T_9(h)\le1.23518m+o(m)$. Separately Theorem 15 gives $\log_2\sum_z r_z^{18}\le17.395058m+o(m)$, $\log_2\Lambda\le30.419149m+o(m)$ and $\mathcal P\le45.62873m+o(m)$.

### The counting problem in equation (36) on page 21

[Quotient forecasts](output/pdf/quotient-forecasts.pdf) studies the count from [Surviving lifts](output/pdf/surviving-lifts.pdf). **The count remains open.** Equation (36) on page 23 of *Quotient forecasts* gives a further restriction with the same asymptotic target.

* **Which agreement matters.** Before reading a bit, use the live lifts to predict a quotient sign. Theorem 1 compares that prediction with the actual bias of the next bit. Lemma 2 charges repeated positive imbalances to the same history. At minimum weight, Section 8 controls the part of the ninth moment where the squared positive projection of the final word excess satisfies $\mathcal V_\parallel\le0.0000568m$, even if the full Hamming distance test is inconclusive.
* **All nine lifts at every restart.** Theorem 3 restricts the remaining count to tuples for which each individual lift has a high score at every starting level. This includes the start of the final run above threshold whenever it starts by level $m$. In (25) the same signed excess must cover both the positive imbalance sum and the squared size of the forecast. On the high bits the comparison also charges disagreement between two conditional sign predictions. When they agree on a concentrated high part, the last quotient can still supply a linear contribution.
* **Actual endpoint arithmetic.** Proposition 4 intersects the forced binary prefix with a ternary suffix congruence at the same lift. For $m=41$, weight 26 and the deliberately reduced depth 31, the three tests on page 13 reduce 35 live candidates to 13, keeping all nine actual hits. A suffix giving the largest possible excess at one cut may be incompatible with the best suffix at another cut.
* **Limit of the sign and window arguments.** Theorem 5 changes both the carries between blocks of the constant and the lift labels. Under those changes the same sign identities and bounds on prescribed windows hold, yet the normalized ninth moment has a lower exponential rate above $0.1577$. This comparison makes no claim of a Collatz counterexample.
* **Certified upper bounds.** Theorem 6 gives $\log_2(1+M/N)\le5.85289J+o(m)$ uniformly and $5.70274J+o(m)$ at minimum weight, where $\log_2 T_9(h)\le1.23535m+o(m)$. Theorem 8 gives the separate bounds $\log_2\sum_z r_z^{18}\le17.400437m+o(m)$, $\log_2\Lambda\le30.423562m+o(m)$ and $\mathcal P\le45.63535m+o(m)$.

### The signed pair estimate in equation (40) on page 25

[Surviving lifts](output/pdf/surviving-lifts.pdf) follows the same quotient history in [Quotient populations](output/pdf/quotient-populations.pdf). A positive imbalance at a prefix may depend on lifts that disappear before the final quotient. The signed estimate remains open. **Equation (36) on page 21** gives an equivalent restricted count.

* **Two distributions at a prefix.** Theorem 1 first samples a completed address with probability proportional to $Z(u)^9$, then chooses one of its actual hits uniformly. Equation (7) gives the exact entropy balance. If $b$ is the conditional mean of the next bit sign and $r$ is the conditional mean of the forced quotient sign, a positive low-bit term in this entropy balance requires $br>0$ and $|r|>|b|/3$.
* **Repeated imbalances.** Theorem 3 bounds a weighted ninth moment. The weight increases with the sum of squared candidate biases on the same path. Its cost is measured by $\mathcal V(u)=4m\sigma(1-\sigma)-2\overline H(u)$, where $\overline H$ is the mean Hamming distance of two hits drawn with replacement from the completed fiber. Corollary 4 also applies to the first crossing of a threshold. Page 11 plots the range controlled at minimum weight.
* **The remaining histories.** Theorem 5 reduces the count to nine distinct lifts with unusually small total pair distance, or to addresses with fewer than $2^{n-m-0.00006m}$ final quotient choices at the same low address and dyadic multiplicity. At minimum weight the second case is empty for large $m$. The remaining sum of 36 pair distances is below $16.7641m$, compared with an independent fixed-weight mean of about $16.7657m$. Equation (35) also requires recurring positive contributions in the last run above threshold.
* **Upper bounds.** Theorem 6 gives $\log_2(1+M/N)\le5.8606J+o(m)$ uniformly and $5.7111J+o(m)$ at minimum weight, where $\log_2 T_9(h)\le1.23577m+o(m)$. By a separate order-17 calculation, Theorem 8 gives $\log_2\sum_s r_s^{17}\le16.472277m+o(m)$, $\log_2\Lambda\le30.425234m+o(m)$ and $\mathcal P\le45.63786m+o(m)$.

### The exact joint estimate in equation (40) on page 26

[Quotient populations](output/pdf/quotient-populations.pdf) studies [the previous note](output/pdf/joint-product.pdf), Proposition 5 and equation (40). The desired inequality $\sum_{w,v}D_\pi(w,v)^8\le N2^{0.001m+o(m)}$ remains open. Each of the eight partners must pass the entire word with its original lift and finish with quotient zero.

* **One list for all anchors.** Theorem 1 uses a fixed list of $8V+1$ integer differences. If $n(w)$ counts successful starts on that list, the exact moment is between $(2V+1)\sum_w n(w)^8/11^8$ and $(2V+1)\sum_w n(w)^8$. The population recursion updates every difference with the same anchor block. Equal current quotients retain their multiplicities.
* **An equivalent signed estimate.** Theorem 2 keeps the signs of the changes in the number of possible completions. The remaining condition is equation (40) on **page 25 of Quotient populations**. It weights a signed sum over pairs by the other seven slots at the same history. An exponential failure requires a linear number of biased levels along a single history. Close lift indices and small conditional counts can be omitted.
* **Earlier quotient parities.** Sections 10–12 use the spacing theorem on prefixes before the last quotient is known. With minimum weights at the cuts, through the tenth cut one may omit pairs agreeing or disagreeing on at least 90% of any observed selection of $J+O(1)$ positions in a bounded number of disjoint windows starting at the cuts. The table on page 12 gives five ranges. This controls repeated patterns of quotient parities. It leaves the signed sum over the other pairs open.
* **An obstruction to grouping blocks.** Theorem 4 gives a restriction on a twenty-block profile that eventually forces all lifts to coincide. On distinct lifts its exact count is then zero. Even with exact local transitions, every direct Hölder estimate of the specified form using overlapping groups of up to four blocks has normalized exponent at least $0.01237$. This lower bound concerns the estimate.
* **Upper bounds.** Theorem 5 moves the terminal cut to the first time $W(s)\log_2 3\ge h$. It gives $\log_2(1+M/N)\le5.9176J+o(m)$ uniformly. The earlier $5.7738J+o(m)$ remains stronger at minimum weight. In a separate argument Theorem 7 gives $\log_2\sum_s r_s^{17}\le16.47758m+o(m)$, $\log_2\Lambda\le30.42953m+o(m)$ and $\mathcal P\le45.64430m+o(m)$.

### The product across all blocks in equation (18) on page 20

[The product across all blocks](output/pdf/joint-product.pdf) studies the middle term of equation (18) in [Counting the same nine lifts](output/pdf/lift-ranks.pdf). Let $P_\pi=\sum_{\mathbf v}\prod_i K_i(\mathbf v)$ for a common weight profile $\pi$, and let $M_\pi$ count the tuples with equal integer values $C_j-R_{v_j}$. Each tuple uses the same nine lifts throughout. **The inequalities in (18) hold. The uniform estimate proposed below them fails, for example, for a partition with a midpoint cut.**

* **Counting with one list per candidate.** For $B_i=s_{i+1}-s_i$, $e_i=W_i\log_2 3-s_i$ and $g_i=\lceil e_i\rceil$, the missing length is $G=e_b+\sum_{i<b}\min(g_i,B_i)$. Theorem 2 bounds $P_\pi/M_\pi$ by $2^{8G+O((b+1)\log m)}$. If $L$ is the entropy deficit of the profile, the list histogram also gives $\log_2(P_\pi/N)\ge8G-9L-O(\log m)$. This lower rate is sharp for a bounded number of cuts when the observed length is at most $J+o(m)$.
* **Counterexamples.** For $(b+1)\log m=o(m)$ and fixed $0<a\le1/2$, a cut in $[am,(1-a)m]$ permits a profile with $\log_2(P_\pi/N)\ge0.7122am-o(m)$, even for a word-dependent rule that always makes such a cut. The midpoint example exceeds the exact count for all words at minimum weight by a factor of at least $2^{0.0671m-o(m)}$. If every block has length $o(m)$, Theorem 4 attains the trivial upper rate on some profiles even with nine distinct lifts.
* **Keeping the integer quotients.** Proposition 5 passes eight differences to the next block. Given an anchor word and all lifts, each partner input is forced or rejected. A zero final state gives exactly $M_\pi$. Theorem 8 uses cuts determined by the height to obtain $\log_2 E_n\le5.9236J+o(m)$ uniformly and $5.7738J+o(m)$ at minimum weight. The latter gives $\log_2 T_9(h)\le1.23891m+o(m)$.
* **Joint versus separate estimates at low cuts.** For $G=o(m)$ with all blocks of length $o(m)$, Corollary 15 gives $\log_2(P_\pi/N)\le0.23858m+o(m)$. Theorem 16 on pages 24–25 imposes common opening parities on a twenty-block profile. One example has no joint tuples with distinct lifts for large $m$. Even on distinct lifts, the separate Hölder estimate for those same restricted factors is at least $2^{0.17464m-o(m)}$ after division by $N$. In a second example, the opening digits leave exponentially many possible lifts. The joint upper rate is $-0.00198$ and the separate lower rate is $0.06670$ after the same normalization.
* **Price.** A separate argument at order 17 weights the possible input differences for each endpoint difference. Theorem 14 gives $\log_2\sum_s r_s^{17}\le16.48668m+o(m)$, $\log_2\Lambda\le30.436902m+o(m)$ and $\mathcal P\le45.65536m+o(m)$. Equation (40) on page 26 states the remaining sufficient estimate for the exact joint count. The target coefficient is $0.001$ in units of $m$.

### Counting the same nine lifts in equation (19) on page 18

[Counting the same nine lifts](output/pdf/lift-ranks.pdf) takes up the simultaneous hits left by [Carry signs and the last quotient](output/pdf/carry-signs.pdf). Equation (19) there filters tuples. The count below it asks how many of the surviving tuples have exactly the same integer difference $C_l-R_{v_l}$ in all nine slots.

* **One list of observations.** Theorem 2 extends the previous Theorem 8 to any fixed number of windows, including overlaps and changing pairs. With one lift fixed, test the pairs $(1,2)$ through $(8,9)$ and finally $(9,1)$ in disjoint windows. After recording $b$ low bits and $c$ final trits of each relative label, write $J'=J-b-c\log_2 3$. For $w$ bits per edge, Theorem 4 reduces the exponent of the number of possibilities from $8(J'-w)_+$ for the path to $(8J'-9w)_+$ for the cycle. At $w=\lfloor8J'/9\rfloor$ the eight relative lifts have at most $2^{o(m)}$ possibilities.
* **How many lists occur?** Theorem 5 bounds the contribution of prescribed collections of lists. Equation (13) on page 11 gives the remaining count of distinct lists attained by actual hits, averaged over the common difference and summed over the first hit. Proposition 6 constructs at least $2^{0.2001m}$ different lists satisfying the nine local observations, a terminal congruence, the disagreement cutoff and all the empirical inequalities in the old (19). The lists share one choice of endpoint representatives and use one tuple of lifts throughout each list. The relaxation omits the full integer equality. The example gives no lower bound for actual hits.
* **Covering the whole trajectory.** Theorem 7 counts errors in the common integer difference. The cost is one bit per missing independent direction per binary position, plus the analogous cost in trits and a logarithmic allowance per test. Corollary 8 on page 19 covers all binary positions by spanning trees that may change between windows. With the remaining trits, the resulting count agrees with the unfiltered ninth moment up to a factor $2^{o(m)}$ after normalization and adding 1. Each observation has $O(\log^2 m)$ output bits. Reading it can require a longer parity window. Equation (18) on page 20 factors the count at prescribed cuts, keeping a single sum over the nine lifts outside the product. The follow-up above bounds this sum and identifies profiles on which the proposed estimate fails.
* **Moment estimates.** Lemmas 10–11 bound the increment of a binary shift moment by sorting the averages and absolute differences within each class of shifts of the same 2-adic valuation. Two calculations at depth 25 give $\log_2 E_n\le6.2337J+o(m)$ and $\log_2\sum_s r_s^{16}\le15.58509m+o(m)$. The first brings the minimum-weight exponent of $T_9(h)$ below $1.25697$. The sufficient exponent is about $0.950956$.
* **Price and limit of the method.** Theorem 14 uses the sixteenth moment with shifts grouped by their low $\lfloor m/3\rfloor$ bits. It gives $\log_2\Lambda\le30.459642m+o(m)$ and $\mathcal P\le45.68947m+o(m)$. Proposition 15 shows that even with exact autocorrelations, the specific upper estimate separating row and column differences at this grouping costs at least $45.2971m-o(m)$ at minimum weight for every integer order from 2 through 32. This limits the estimate only. The price itself could be lower.

### Retaining the carry signs in Proposition 8

[Carry signs and the last quotient](output/pdf/carry-signs.pdf) pursues Proposition 8 of [Shared digits in nine Collatz suffix sets](output/pdf/shared-digits.pdf). Nine paths share each new input bit. The proof keeps the signs from actual binary addition inside short groups of digits. In the final block, every allowed low entry determines its entire high quotient. These forced high digits must agree around every rectangle of the array.

* **The upper bound.** Theorem 3 uses twenty blocks. It gives $\log_2 E_n\le6.257J+o(m)$, improving on $6.515J+o(m)$. At minimum weight the upper exponent of $T_9(h)$ drops from $1.275996$ to below $1.25812$. The sufficient exponent is about $0.950956$. The numerical estimate uses the forced high digits and relaxes the remaining rectangle tests. At $(m,k)=(280,178)$ the exact two-column count with different column shifts is only $8.728\%$ of the count after projecting away the high quotient. This finite ratio plays no role in the proof.
* **The obstruction.** Proposition 4 keeps *all* carry signs and the exact integer quotient in each separate block average. At critical weight the logarithm of the resulting product is at least $0.1899m-o(m)$, against an allowance of $0.001m$. Nine equal beginnings can support many columns at once. This lower bound applies only to the product used for the upper estimate.
* **What survives across blocks.** Theorem 5 bounds the total length of agreements, after subtracting the starting heights, by $\log_2|v-v'|+o(m)$ for the same two distinct lifts over any fixed number of disjoint windows with equal starting weights. Theorem 7 uses this to count missing paths jointly and takes account of unusual weight profiles of a known path. At density $0.96$ in the shared beginnings, this removes the example with $4.9\%$ shared. At $4\%$ shared, the separate averages can still lose more than $0.0583m$ while passing the common $J$ budget, the disagreement cutoff and the conditional entropy tests on parity windows.
* **The remaining count.** Theorem 8 applies the exact terminal equality again. Matching $b$ binary lift digits and $c$ ternary endpoint digits costs a further $b+c\log_2 3$ bits in the separation bound when at least $c$ odd steps remain after the windows. The test on page 18 uses all three kinds of digits. The unresolved estimate concerns actual simultaneous hits with the same lift indices throughout.
* **The uniform price.** Theorem 12 improves the separate upper-address estimate. A new fourth-moment calculation uses depths 20 and 21 in bases two and three. Placing the leftover bits first gives a complete grid of frequencies at the last block. This gives $\max_u h_u\le2^{0.933592m+o(m)}$ and the earlier price bound $\mathcal P\le45.95191m+o(m)$.

### Shared high digits in Theorem 12, equation (19)

[Shared digits in nine Collatz suffix sets](output/pdf/shared-digits.pdf) follows up on [Joint bounds for the moment increments](output/pdf/joint-increments.pdf). At each step one fresh bit chooses between a column of nine parities and its complement. Both choices have the same number of disagreeing pairs. The signed sum in (19) is called $G$ in the new note.

* **The remaining probability estimate.** Lemma 1 shows that the target for $G$ is equivalent to the same bound on simultaneous hits over the retained tuples. After a change of probability on the common bits, Theorem 3 bounds the part with at least $17.98$ disagreeing pairs per step on average, out of 36, by $2^{-0.00124m+o(m)}$. This estimate applies to the normalized simultaneous hits. Equation (4) gives the remaining tail bound, including equality of all nine integer differences. Theorem 9 further restricts it by requiring enough conditional entropy in every window of $J$ bits starting at $s\le m-2J$.
* **The full moment.** Theorem 7 gives $\log_2 E_n\le6.515J+o(m)$ and $|G|\le2^{6.515J+o(m)}$, where $J$ is the lift depth below. This controls fifteen consecutive blocks of the common address. At $k=\lceil m/\log_2 3\rceil$ the upper exponent of $T_9(h)$ drops from $1.325836$ to below $1.275996$. The sufficient exponent is about $0.950956$. Proposition 8 proves that optimizing only the orders and tilts in the block estimate leaves at least $0.025m$ in its critical upper bound for $\log_2 E_n$. The target allows $0.001m$.
* **The uniform price.** Theorem 13 takes a separate route. Every row in a family of shifts sharing their low $\lfloor m/3\rfloor$ bits has an input in one prescribed interval that survives the first $m+\lfloor m/3\rfloor$ steps. Four blocks of the inverse parity address control the mass of every such interval. This gives $\max_u h_u\le2^{0.934451m+o(m)}$, $\log_2\Lambda\le30.661227m+o(m)$ and $\mathcal P\le45.99185m+o(m)$. Corollary 14 also bounds the initial moment increments through $4\lfloor J/3\rfloor$ by $0.000467m+o(m)$.

The price target and the tail estimate remain open. The spacing arguments use the subspace theorem and give no effective starting length. The tables on coarser fibers illustrate the effect of centering before the short-relation test.

### Joint control of the increments in equation (11)

[Joint bounds for the moment increments](output/pdf/joint-increments.pdf) studies equation (11) in [The common remainder](output/pdf/common-remainder.pdf). Write $Q=2^m$, $D=3^k$, $p=1/\log_2 3$ and $d=H_2(p)$. A word survives when its first $j$ parities contain at least $pj$ ones for every $j$. Let $h_u$ count surviving two-block starts $x+Qu$ with $0\le x<Q$.

* **Counting starts.** At $b=\lfloor m/5\rfloor$, let $m_b(c)$ count surviving first words of weight $k$ whose integer endpoints equal $c\bmod 2^b$. Theorem 6 bounds both their sixth and ninth moments. All shifts sharing the same low $b$ bits use a common set of second-block prefixes. Applying Hölder's inequality to their union in Corollary 7 gives $\max_u h_u\le2^{0.941727m+o(m)}$ before merging rows. This argument uses the moment estimate through $k/m=0.642$ and the binomial count above it.
* **Uniform price.** For $p\le k/m\le0.636$, Theorem 8 inserts the row union bound into [Theorem 1 on grouping shifts](output/pdf/endpoint-collisions.pdf). It gives $\log_2\Lambda\le30.845443m+o(m)$ and $\mathcal P\le46.26817m+o(m)$. The earlier whole-family construction gave a uniform coefficient of about $46.55782$. The price question is stronger than the count in Proposition 5.
* **Binary increments at the entropy depth.** Set $h=\lfloor mH_2(k/m)\rfloor$, $V=\lfloor(D+\lfloor kD/(3Q)\rfloor)/2^h\rfloor$, $J=\lfloor\log_2 V\rfloor$ and $i=5\lfloor J/4\rfloor$. Theorem 10 proves
  $$\sum_{j<i}L_j\le0.000706m+o(m).$$
  At critical weight $i/m$ tends to $0.06255559\ldots$. The earlier estimate below $J$ controlled about $0.05004447m$ bits up to $o(m)$. Theorem 11 gives an upper exponent below $1.325836$ for the full critical ninth moment, improving on $1.330276$. The sufficient target is about $0.950956$.
* **What remains.** At a given low residue $a$, each lift $v$ specifies a prefix and a translate of a suffix set. Equation (17) retains the full quotient of the suffix constant. Subtract each set's mean on that fiber. Theorem 12 reduces the remaining task to the signed sum of nine centered indicators at the same high digits, after discarding tuples satisfying the short linear relations in (18). The desired upper estimate is equation (19). Theorem 13 controls equal sums of three differences through the last bit. Proposition 14 gives a comparison family showing why this latter statistic leaves room for large ninth moments.

The proof splits the parity sequence into five consecutive blocks and estimates the Fourier transform of each one at the frequencies selected by the common remainder. A cut at the largest value of $j+\log_2(3)(w-w_j)$ lets the binary prefix and ternary suffix estimates account for the real size of the block constant. The spacing lemmas use the subspace theorem and give no effective starting length.

### The common remainder in Proposition 8 and equation (19)

[The common remainder](output/pdf/common-remainder.pdf) follows up on the [ninth-moment note](output/pdf/ninth-moment.pdf). Set $Q=2^m$, $D=3^k$, $a_*=H_2(k/m)$ and $H=2^{\lfloor a_*m\rfloor}$. Write each integer endpoint as $t=c+Hv$, where $0\le c<H$. Nine endpoints in one class must all use the same quotient $A$ and remainder $\phi$ in $Qc=DA+\phi$. Taking pair differences eliminates both.

* **What a suffix must supply.** Cut after $i$ steps at state $y$ with prefix weight $w$. Write $R=3^{k-w}$ and $Z=2^{m-i}t-Ry$. Test whether $Z$ is between the extreme allowed suffix constants and whether some permitted constant $S$ has the same residue modulo $R$ and the same quotient $\lfloor Z/(LR)\rfloor$ on division by $LR$. Theorem 1 repairs each accepted row by one of at most $2(m+1)(2L-1)$ translations. At a halfway cut with $L=m+1$, the resulting ninth moment differs from the true moment by at most a polynomial factor.
* **Why the quotient matters.** At $k/m\to0.636$ and a halfway cut, Theorem 5 shows that using the interval and residue alone gives a ninth-moment exponent at least $a_*+0.0247356$, above the target $a_*+0.001$. This holds even with the exact common remainder and all 36 separation tests. The excess is an overcount of candidates. Theorem 4 also rules out an interval alone on a tail of length $\lfloor0.00024m\rfloor$ for a different sequence of weights.
* **The remaining sum.** For one representative per row, put $C_z=Qt_z-Dx_z$. Count the low binary digits of the differences $C_z-[QHv]_D$ for signed lifts $|v|\le V$ as defined on page 10. Theorems 6–8 convert the desired ninth-moment estimate to a bound on the nonnegative increments $L_j$ in equation (11). Their sum for $j<\lfloor\log_2 V\rfloor$ is $o(m)$ uniformly. Proving $\sum_{j=\lfloor\log_2 V\rfloor}^{n-1}L_j\le0.001m+o(m)$ would suffice.
* **Finite search.** Theorem 9 extends the exclusion $G_9=0$ from $m=114$ to $m=122$. The control allowing separate remainders also excludes these tuples. At $m=118$ the shared test reduces surviving nodes from 71,029,906 to 50,122,506. Page 17 exhibits a branch at $m=122$ where all 36 pair inequalities hold but two of the nine labels require $\phi/D>0.954$ and $\phi/D<0.029$ respectively. The ordinary ninth moment still counts tuples with repeats.

### The ninth moment in Corollary 6

The [ninth-moment note](output/pdf/ninth-moment.pdf) takes up Corollary 6 of [Endpoint collisions and repeated residuals](output/pdf/endpoint-collisions.pdf). Write $\alpha=\log_2 3$, $d=H_2(1/\alpha)$, $a_*=H_2(k/m)$ and $h_*=\lfloor a_*m\rfloor$. Let $n_h(c)$ count distinct rows of $X$ congruent to $c$ modulo $2^h$. The sufficient estimate is

$$
T_9(h_*)=\sum_c n_{h_*}(c)^9\le 2^{(a_*+0.001)m+o(m)}.
$$

* **Arithmetic separation.** Take a representative input $x$ for each row and its integer endpoint $t$. Write $Qt=Dx+C$ with $Q=2^m$ and $D=3^k$. For nonzero $n$ let $\operatorname{sm}(n)$ be its largest divisor of the form $2^i3^j$ and $\operatorname{core}(n)=|n|/\operatorname{sm}(n)$. Theorem 1 applies the subspace theorem at the real place and at 2 and 3 to prove
  $$\Psi=\frac{\operatorname{core}(\Delta t)|\Delta C|}{D\operatorname{sm}(\Delta x)}\ge 2^{-o(m)}.$$
  Theorem 2 gives $\log_2 T_9(h)\le a_*m+8\min\{m-h,d(\alpha k-h)\}+o(m)$. At minimum weight, this lowers the exponent at $h_*$ from about $1.350311$ to $1.330276$. The target is about $0.950956$.
* **What remains to count.** Let $G_9(h)$ count ordered tuples of nine distinct rows in one class with $\Psi>2^{m/8000}$ for all 36 pairs. Comparing two neighbors of the same row gives a bound on the number of pairs with small $\Psi$. Theorem 4 proves
  $$G_9(h)\le T_9(h)\le 2G_9(h)+|X|\,2^{0.001m+o(m)}.$$
  Thus the proposed ninth-moment estimate is equivalent to the same estimate for $G_9(h_*)$. Equation (10) gives an alternative sufficient test using intersections of nine translates of a projected suffix set. The deterministic intersections remain uncontrolled.
* **Finite exclusions.** Write $t=c+2^h v$. The unknown common quotient $\lfloor Qc/D\rfloor$ drops out of every pair difference. Revealing its low bits simultaneously constrains the input prefixes for all possible lifts $v$. Theorem 7 proves that every entropy-depth class has at most eight distinct rows through $m=84$. With the additional pair test, $G_9(h_*)=0$ through $m=114$ for every representative choice. Neither assertion makes the ordinary ninth moment vanish. Equation (18) bounds the count using surviving lifts even if the search tree stays nonempty.
* **Why the remainder matters.** Write $Qc=DA+\phi$ with $0\le\phi<D$. Proposition 8 gives a test equivalent to the ninth-moment estimate using $\lceil\log_2(D/Q)\rceil$ leading bits of $\phi/D$ along with $A$. At the critical slope even discarding the remainder costs only $2^{o(m)}$. At $k/m\to0.636$, Theorem 9 proves that the same relaxation costs too much. Its excess exponent above $a_*$ is at least $0.0248624$, while the target permits $0.001$. This test requires at least $(0.00265137-o(1))m$ remainder bits. Corollary 10 shows that even genuine labels passing all 36 pair tests can be overcounted when different true classes are pooled. This lower bound applies only to the relaxed count.

### Bounding the shift families in Theorem 4

The [endpoint note](output/pdf/endpoint-collisions.pdf) studies the shift sets $S$ in Theorem 4 of the [lifted path note](output/pdf/lifted-cancellation.pdf). Each subset $U$ must use at least $2^L |U|^{1/96}$ different rows and at least that many columns. The target is $2^{32L}|S|\le 2^{30m+o(m)}$ uniformly in the admissible weights and levels.

* **Counting shifts.** Let $a$ count viable first words, $b=|Y|$, and $b_h$ count the projections of $Y$ modulo $2^h$. If the union of rows over shifts sharing any fixed low $h$ bits has size at most $U_h$, then
  $$|S|\le\min\left(2^{-L}ab,\ 2^{-96L}a b_h U_h^{95}\right).$$
  Theorem 1 also bounds the actual price by $\tfrac32\log_2(U_h^{31}a b_h^{31/95}b^{64/95})$.
* **The exact endpoint.** For a parity word with zero-based one positions $i_r$, form the least residue $V=-\sum_r 2^{i_r}3^{-r}\bmod 2^{m+h}$. Its endpoint modulo $2^h$ is $-3^k\lfloor V/2^m\rfloor$. This keeps the carry from the entire sum. Fixing the suffix and prefix weight rotates the prefix residues by a common amount. Counting them in circular intervals gives a bound for every shift prefix at once.
* **Repeated residuals.** Theorem 4 of the endpoint note counts each shift at the first time its conditional mean rank crosses the threshold. Proposition 4a gives an exponential bound on repeated positive jumps below a fixed ceiling, even when the final rank is small. Proposition 4b verifies the target for the part of $S$ with $L\le 0.907m$ and squared positive relative gains totaling at least $m/8$. A linear number of smaller gains can evade that test.
* **What would suffice.** Put $a_*=H_2(k/m)$ and $h_*=\lfloor a_*m\rfloor$. Let $n_h(c)$ count the distinct endpoints in $X$ that equal $c$ modulo $2^h$. By Corollary 6 of the endpoint note, the single-block estimate
  $$\sum_c n_{h_*}(c)^9\le 2^{(a_*+0.001)m+o(m)}$$
  would imply $\sum_s r_s^{32}\le2^{29.99984m+o(m)}$. Proposition 7 gives an alternative. Failure of the grouping bound would require more than $2^{(0.9076+\epsilon)m}$ endpoints along a subsequence for some $\epsilon>0$, each satisfying $b_h n_h(x)>2^{0.90642m}$ at **every** depth. Neither sufficient test has been proved uniformly.

**Finite result.** Theorem 8 certifies both $2^{32L}|S|<2^{30m}$ and $\mathcal P<45m$ for all 444 pairs through $m=419$. Of the 109 pairs from 365 to 419, 26 pass at depth zero and 83 use the first 50 parity bits. At $(365,232)$ the old word-count estimate exceeded the target by about 1.87 bits. The new upper estimate is 7.630 bits below it. Proposition 9 proves that keeping the prefix length fixed cannot yield the uniform bound by this particular argument. At critical weight the prefix would have to cover at least $(0.88067058-o(1))m$ steps.

### The lifted path and the uniform bound in Corollary 6

The [lifted path note](output/pdf/lifted-cancellation.pdf) studies $E_m-\mathcal O=\log_2\Lambda-30m$ using the lift $(k_j,j)$, where $k_j$ counts odd steps. The normal coordinate $2j-3k_j$ must be corrected for the drift of $\log_2 3$ away from $3/2$.

* **Actual paths.** An interval of $n$ steps with $w$ odd inputs has multiplier $3^w/2^n$. Proposition 1 bounds the normalized rank norm contributed by words with any interval reaching $2^{0.09232m}$ by $2^{0.906237m+O(\log m)}$, below the target exponent $29/32$.
* **Averaging and signs.** Fix an integer endpoint for each row. Average its mass over the $3^i$ integers in $[0,3^{k+1})$ sharing its low $k+1-i$ ternary digits. Along each such progression the next sign flips after $2^j$ steps. Theorem 3 bounds the projected signed norm by $2^{0.906244m+O(\log m)}$ whenever $j-i\log_2 3\le0.0453m$. At $i=0$ this recovers the previous range for the original differences.
* **What remains.** Write $Z_j(s)$ for the actual signed increment minus its projection at the first allowed $i$, after removing the exceptional words. For each $j,L$ take shifts with $Z_j(s)\ge2^L$. Consider a subset $S$ for which every $T\subseteq S$ uses at least $2^L |T|^{1/96}$ rows and at least that many columns. Theorem 4 shows that the uniform bound is equivalent to proving $2^{32L}|S|\le 2^{30m+o(m)}$ for all these choices. Equation (13) also forces repeated positive residuals along the same shifts in any failure.
* **A limitation of winding data.** Theorem 5 gives two comparison systems with identical lifted words, genuine continuations and the same assigned endpoints modulo $2^h3^\ell$, with $h=\lfloor0.02m\rfloor$ and $\ell=\lfloor0.01m/\log_2 3\rfloor$. One meets the target and the other fails it by a linear amount. The comparison changes the fine assignment of endpoints, which the true Collatz map fixes. It supplies no counterexample for Collatz.

At $(m,k)=(19,12)$, before removing exceptional words, the normalized $L^{32}$ imbalance at level 15 is $0.091389$. With nine ternary digits averaged, the projected norm is $0.001209$ and the residual norm is $0.091269$. These are separate vector norms. Page 12 plots every resolution at this weight.

### Cancellation and overlap together

Equation (8) and Theorem 9 below refer to the [shift-overlap note](output/pdf/shift-overlap.pdf). [Winding geometry and cancellation](output/pdf/cancellation.pdf) combines them in Corollary 6 on page 10.

* **Cancellation.** Theorem 3 extends the estimate on the signed differences $D_j$ to $j\le0.0453m$. Cutting the first parity word after $\lfloor j/\log_2 3\rfloor$ odd steps lets a fixed suffix and the revealed shift bits constrain an endpoint modulo powers of both 3 and 2. This bounds even the sum of absolute values. Cancellation at later levels remains to be proved.
* **Grouping.** Write $\mathcal U=\sum_s r_s^{32}$. Theorem 4 defines $\Lambda$ by maximizing $\sum_s b_s^{1/3}$ over nonnegative shift weights. For each row set $U$, the weights of all shifts whose rows lie inside $U$ must sum to at most $|U|^{96}$. Impose the same constraints on columns. The best Theorem 9 estimate $P_{\rm grp}$, allowing arbitrary groupings across tensor powers, is $\tfrac32\log_2\Lambda+O(\log(m+1))$ bits.
* **Actual cost.** Choose the shift $S$ with probability $r_s^{32}/\mathcal U$. Sample a uniform tuple $A$ of 48 matching rows and take $B=A+S$. Let $\mathcal L=\max(H(S\mid A),H(S\mid B))$ in bits. Theorem 5 bounds the actual cost from below, including for every integral lift modulo two.

With $E_m=\log_2\mathcal U-30m$ and $\mathcal O=\log_2(\mathcal U/\Lambda)$, the resulting comparison is

$$
E_m-\mathcal L\le\tfrac23\mathcal P-30m\le E_m-\mathcal O+O(\log(m+1)).
$$

The signed differences determine $E_m$ by the moment identity on page 4. Grouping succeeds exactly when $E_m-\mathcal O\le o(m)$ uniformly. A failure of this test would still leave room for other tensor constructions. At $(m,k)=(19,12)$ the new all-shift count gives $336.1898<\mathcal P\le P_{\rm grp}<336.2243$ and $336.2229<P_{\rm grp}$. At $(30,19)$ the largest $\|D_j\|_{32}/\bar r$ is about $0.005739$ at $j=28$.

### Earlier results from the shift-overlap note

* **What the ranks miss.** Sections 2–4 of the follow-up bound the cost using overlaps among the row and column sets. Corollary 4 gives a condition under which the rank-moment test is sharp up to $o(m)$, even for integral lifts. Sections 5–6 give two families of general shift tensors with identical ranks at every shift and costs on opposite sides of $45m$. These are comparison examples, and neither is asserted to arise from Collatz.
* **The remaining estimate.** Equation (8) expresses the effect of revealing a shift bit as a signed sum of continuation counts. The moment test is equivalent to bounding the largest normalized $L^{32}$ norm of these differences by $2^{29m/32+o(m)}$. Proposition 7 proves the estimate through $j\le0.0214m$. Equations (11)–(12) give a cumulative test that allows exceptional levels.
* **What the construction achieves.** Theorem 9 splits a tensor power according to the product of its ranks. For the high ranks one site can test membership after receiving both a row and a shift. This gives $\mathcal P\le48\log_2|X|+\tfrac{96}{95}\log_2|Y|$. At critical weight the whole set of shifts still needs the moment estimate to reach the asymptotic target within this family of bounds. This motivates using smaller groups.
* **What the finite results show.** The three upper bounds prove $\mathcal P<45m$ for all 335 admissible pairs through $m=364$ and for $(365,231)$. At $(365,232)$ the best estimate using the two word counts exceeds $45m$ by about 1.87 bits. This gives no lower bound on the actual cost. At $(19,12)$ the overlap calculation puts the cost strictly between 336.014 and 336.225 bits. At $(30,19)$ the ratio $\|r\|_{32}/\bar r$ under uniform shifts is about 1.000461.

## What changes in the reduction

Use the odd Syracuse orbit $x_{j+1}=(3x_j+1)/2^{b_j}$, with $b_j=v_2(3x_j+1)$ and $B_n=\sum_{j<n}b_j$. Write $\alpha=\log_2 3$ and $d=H_2(1/\alpha)=0.9499555271\ldots$, where $H_2$ is binary entropy.

* **One fixed shadow.** A single order-six character modulo 9 gives a projected observable with values $1,2,3,3,2,1$ on valuations $1,2,3,4,5,0\bmod6$. Its geometric-law mean is $5/3$. The upper limiting mean on an orbit avoiding 1 is at most $\log_2(22/7)<5/3$. An orbit reaching 1 has limiting mean 2.
* **One-orbit counting.** On an orbit without repetitions, at most $O(2^{dm}/\sqrt m)$ points lie in $[2^{m-1},2^m)$. The proof shifts the finite set of visits below $2^m$ forward by $m$ shortcut steps, then uses the parity bijection. In particular $\sum_j 1/x_j$ converges.
* **A shorter qualitative reduction.** On every orbit without repetitions, $B_n-n\alpha\to-\infty$. On any eventually periodic positive orbit it tends to $+\infty$. Qualitative stabilized residue cluster extinction (SRCE), in the sense of Problem 1 on page 102 of the collected manuscripts, is therefore equivalent to eventual periodicity for all starts. This bypasses the Exit Inequality for that implication. It supplies no time bound and leaves cycle elimination separate.

Sections 1–4 of the note contain the proofs and a reformulation using the same infinite series over the reals and the 2-adics. The bibliography identifies the six source manuscripts. The arguments are given on paper and have not been formalized in Lean.

## Why two blocks?

The shortcut map halves an even integer and sends an odd integer $y$ to $(3y+1)/2$. Put $Q=2^m$. The first $m$ parity bits depend bijectively on $a=x\bmod Q$. If there are $k$ odd steps in that block, then

$$
T^m(a+Qu)=T^m(a)+3^ku .
$$

The next block sees the residue of the right side modulo $Q$. For starts in $[Q,2Q)$ the upper bits have the prescribed value $u=1$. Averages over all $u$ do not settle this case.

Section 5 proves that the one-block exponent $d$ is sharp. Sections 6–7 ask whether the tensor joining 48 choices of first and second blocks with the **same** upper bits admits an ATG cost at most $45m+o(m)$ in the near-critical weight range. The original implication would reduce the two-block exponent to at most $0.946$. The new direct count improves that consequence independently of the proposed price. The simplest binomial lift preserves parity and fails the cost test. Section 9 explains the stronger, address-specific estimate needed for an actual divergence exclusion.

## Reproduce the calculations

Run from the repository root on a Unix-like system. The standard checks use Python 3.10 or later with no third-party packages. Regeneration uses GNU Make and a C++17 compiler supporting signed and unsigned 128-bit integers and population counts, such as GCC. The island scans, signed scale scan, positive return sieve, continuation pair counts and run counts also use OpenMP. The seventy-one research notes, the synthesis and the continuation summary use pdfLaTeX. The standalone vector figures use ReportLab. The diagrams in Synchronized intervals, Weak shifts on one history, Joint support of two Collatz keys, Recurring lists of complete keys, Counting stable pairs by their projections, Signed differences across both triples, Collisions and mixed projections, Simultaneous recurrence at rank two, Varying steps on Collatz lines, Common divisors across progressions, Parity and divisor proximity, Signed carry windows, Odd ranks and carry-only failures, Cancellations and carry failures, Three readings of one terminal gap, Matching the auxiliary histories, Trees of common ranks, Recurrence at the exact quotient, Partner choices across bins, Global arithmetic compatibility, and Two ratios at one reference quotient use TikZ.

| Command | Result |
| --- | --- |
| `make check` | Check the reductions, small endpoint counts, all 59 signed levels, the 356 pairs of resolutions, the weight table, the overlap certificates, the endpoint bounds given the archived peaks, the numerical constants, all lattice certificates, the lift masks, the candidate inputs, recovery of the full classes, the exclusion trees, the common-remainder example, the moment identities, the suffix corrections, the Fourier bounds, the rotations, both five-block formulas, shared translations, centered products, four-block address intervals, carry signs, terminal quotients, conditional counts, cycle partitions, mixed autocorrelations, the shift moment bounds, joint counts, the depth-64 and depth-122 certificates, weighted differences, signed quotient changes, population histograms, survivor entropy, first crossings, array schedules, the depth-124 certificates, quotient forecasts, ternary suffix maxima, the comparison model, compatible suffixes, mixed residues, translated middle words, the staged valuation bounds, the bit predictions at a common anchor, ternary cell counts, projected completion sets, upper-level entropy inequalities, link recovery, translated high-digit histograms, equal sums of bin labels, the fourth and sixth moment rates, genuine block replacements, pair transitions, four-corner incidences, shared nine-hit patterns, the population bounds, the signed-gap estimates, the first descent calculation, the translation entropy certificates, the synchronized intervals, the terminal product, the exterior counts, the two directions of digit prediction, the repeated terminal tests, seven-word extensions, pairs of completing triples, joint rectangle counts, multiword relations, family participation, two-key overlap, joint parity moments, three-key coverage, stable sublist tests, four-key intersections, recovery from three lists, six matchings on private triples, short conserved normals, the price and population rates, collision energies, mixed projections, simultaneous recurrence, parity distance estimates, progression steps, the seven window bounds, common divisor lists, weighted collisions, the sparse comparison, the two-state parity prediction, terminal residue probabilities, ternary carry increments, selected digit intervals, terminal cancellation examples, odd-rank queues, the two-sided carry forecast, the terminal matching costs, the projection bounds, quotient recurrence, replacement grids, the moving-front construction, occupancy thresholds, conditional moments, the uniform price calculation, the island reconstruction, the recovery bounds, the suffix counts, the least residues, the consecutive-depth averages, the boundary sums, the joint image ranks, the marked continuations, the scale intervals, the integer covers, the signed cycle bounds, the complete character sums, the solenoid lifts, antipodal comparisons, positive return calculations, phase counts, ternary chains, recurrence intervals, the two-sided tests, the full-height exponents and the four-block bound. |
| `make reproduce-overlap` | Rebuild the overlap and weight tables and a smaller profile through 22 of 30 bits. Compare both counters with direct enumeration on small inputs. |
| `make reproduce-profile` | Recompute the full rank and signed profiles including all 30 bits. The two large arrays alone occupy 4 GiB. |
| `make reproduce-intersections` | Recompute all large intersections at $(19,12)$ and compare both new counters to direct enumeration on six small instances. |
| `make reproduce-lift` | Regenerate the dyadic and ternary profiles and compare every rank vector with direct counts on seven small instances. |
| `make reproduce-endpoints` | Recompute the three endpoint tables and check both counters against direct enumeration on seven small instances. Allow about 3 GiB of working memory. |
| `make reproduce-ninth` | Regenerate the two endpoint histograms, the candidate inputs and the modular certificates. Check both counters on eight small instances. |
| `make reproduce-sieve` | Regenerate all 24 entropy-depth exclusion profiles and test both search modes on six smaller instances. |
| `make reproduce-common` | Recompute the two remainder moment tables. Compare 15 small trees and 96 synthetic graphs with independent searches. |
| `make reproduce-common-search` | Recompute all 40 searches including the controls. The two runs at length 118 take the most time. |
| `make reproduce-increments` | Regenerate both rotation tables and the primitive Fourier bounds through ten ternary digits. Run the independent checks. |
| `make reproduce-shared` | Regenerate the ternary fourth moments through depth 19, the disagreement histograms and the signed and absolute products. Check the fixed fifteen-block schedule and all rate bounds. Allow 3 GiB of working memory. |
| `make reproduce-carries` | Regenerate the carry averages, terminal comparisons and ternary fourth moments through depth 21. Check the twenty-block schedule and compare short segmented orbits with direct convolution. Allow about 2 GiB of working memory. |
| `make reproduce-lift-ranks` | Recompute the nine-window counts and both depth-25 autocorrelation certificates. Compare the results byte for byte and verify the small convolutions directly. Allow about 2 GiB of working memory. |
| `make reproduce-height` | Regenerate the 63 profile counts, 92 kernel numerators and 120 array bounds, compare them byte for byte and test the upper lists on short correlations. |
| `make continuation-summary` | Render the three figures and the nine-page companion to the synthesis. |
| `make check-continuation-summary` | Check the PDF links, figures and reported comparisons against the source tables. Requires PyMuPDF 1.24 or later. |
| `make scatter` | Render the three figures and the 21-page paper on scattered runs. |
| `make check-scatter` | Check the bounds, eight-row count, reference law, exact scans and cross-checks at 126 letters. |
| `make reproduce-scatter` | Regenerate all three tables and compare byte for byte. |
| `make run-agreements` | Render the figures and the 21-page paper. |
| `make check-run-agreements` | Check the constants, direct scans, mixed tests and all tables, then compare a compiled scan through $m=18$. |
| `make reproduce-run-agreements` | Recompute all four CSV files and compare byte for byte. The full pair histogram runs through $m=28$ and the residue tables through $m=34$. |
| `make continuation` | Build the two vector figures and 20-page continuation paper. |
| `make check-continuation` | Check the constants, progressions and both histograms, compare direct enumeration through $m=15$ and run the compiled counter through $m=18$. |
| `make reproduce-continuation` | Recompute all ordered-pair counts through $m=28$, compare all three tables byte for byte and run the Python checks. |
| `make four-block` | Render the two vector figures and the 15-page paper. |
| `make check-four-block` | Verify the rates, small exact gap laws, congruences, forecast changes and compiled counts through $m=18$. |
| `make reproduce-four-block` | Recompute the binary primitive sum at depth 23 and compare all three tables through $m=34$ byte for byte. |
| `make replay-four-block-ternary` | Separately regenerate all 23 ternary levels from the phase seeds and compare the archived table. This is the longest of these four checks. |
| `make resolutions` | Render five figures and build the paper on recurrence across consecutive resolutions. |
| `make check-resolutions` | Verify the interval and packing estimates, clock profiles, binary and ternary counts, entropy rates, common starts and small compiled scans. |
| `make reproduce-resolutions` | Rebuild all four tables, including the scan through $2^{28}$ on one thread, and compare them byte for byte. |
| `make phases` | Render the three figures and build the paper on targets near powers of three. |
| `make check-phases` | Check the return arcs, ternary chains through 12 shortcuts and the 15 early target families. |
| `make reproduce-phases` | Also regenerate the 130 chain counts and all 15 families, then compare both CSVs byte for byte. |
| `make returns` | Build the paper on positive integer returns and its three figures. |
| `make check-returns` | Check the pair process, terminal quotient identities, ternary filter, archived maxima and direct enumeration at four smaller cutoffs. |
| `make reproduce-returns` | Also scan all starts through $2^{43}$ from scratch and compare the twelve rows byte for byte. Allow about 8–10 minutes on two threads and about 700 MiB of memory. |
| `make solenoid` | Draw both solenoid figures and build the paper. |
| `make check-solenoid` | Compare branch diagrams, rank distances, ternary laws, signed lifts, opposite points on the circle and the integer recurrence. |
| `make scales` | Draw both scale figures and build the paper. |
| `make check-scales` | Regenerate and compare the length and cover tables, replay the archived survivors, test small scans and verify the interval and Fourier calculations. |
| `make reproduce-scales` | Also scan both signs through $2^{40}$ with a 27-bit split and compare both lists. Allow several minutes on two threads. |
| `make cross-check-scales` | Repeat both full scans with a 28-bit split and compare the lists. |
| `make precision` | Draw both precision figures and compile the note. |
| `make reproduce-precision` | Recompute the paired ranks and four large examples. Compare both tables, verify the image and continuation tests and replay the archived origins. |
| `make average` | Draw the three figures on consecutive depths and compile the note. |
| `make reproduce-average` | Run the 27-bit suffix search, replay all survivors at depth 150, compare both new tables and check all windows. |
| `make cross-check-average` | Repeat the 29-bit suffix scan and compare the sorted survivor list. |
| `make suffix` | Draw the three suffix figures and compile the note. |
| `make reproduce-suffix` | Search all odd starts through $10^{11}$ with a 27-bit split, compare both tables and run the suffix checks. |
| `make cross-check-suffix` | Repeat the record search with a 29-bit split and compare every entry. |
| `make recovery` | Draw the support triangle, the measured recovery and the 251-cell family, then compile the note. |
| `make reproduce-recovery` | Replay the archived endpoints at three resolutions, compare all three tables and run the arithmetic checks. |
| `make island` | Plot the two views of the 729 crossing and the change with resolution, then compile the island note. |
| `make reproduce-island` | Scan through 100 billion at split 26, regenerate and compare all four tables, then check four smaller scans against literal delays. |
| `make cross-check-island` | Repeat with split 25, a different jump length and a different small-value cutoff. Compare all recovered starts. |
| `make bin-occupancy` | Compile the note on entropy-depth bins and the new uniform price estimate. |
| `make reproduce-bin-occupancy` | Recompute the 88 threshold searches and the depth-26 increment. Compare both files and run the independent small cases. |
| `make aggregate-mass` | Render the probability chart and compile the note on simultaneous families. |
| `make reproduce-aggregate-mass` | Regenerate the three-path probabilities, check all 60 rows and certify both entropy-depth bin maxima. |
| `make reference-ratios` | Compile the note on joint likelihood ratios and simultaneous returns. |
| `make reproduce-reference-ratios` | Regenerate the reference ratio table and check the graph weights, exponents and restricted constructions. |
| `make global-compatibility` | Compile the note on simultaneous returns and terminal quotient precision. |
| `make reproduce-global-compatibility` | Regenerate the three quotient tables and run the whole-word and margin checks. |
| `make varying-partners` | Compile the note on joint grids, forced changes and the logarithmic-depth construction. |
| `make reproduce-varying-partners` | Regenerate both tables, check the four graphs with whole links and verify the rate and construction bounds. |
| `make quotient-grids` | Compile the note on local differences and recurrence across bins. |
| `make reproduce-quotient-grids` | Regenerate both tables, verify the block and record bounds and check weighted resampling on the three graphs. |
| `make tree-differences` | Compile the note on integer differences and the shared tree budget. |
| `make reproduce-tree-differences` | Compare weighted supports and collision counts, verify the list thresholds and test the relaxed quotient example. |
| `make rank-trees` | Compile the note on simultaneous recurrence of the six products. |
| `make reproduce-rank-trees` | Regenerate the tree counts, compare all 96 rows and verify the arithmetic and packing bounds. |
| `make matched-carries` | Compile the note on matching and distant parity observations. |
| `make reproduce-matched-carries` | Repeat the search, regenerate and compare the weighted table, and check the construction and projection bounds. |
| `make triple-carries` | Compile the note on simultaneous terminal carries. |
| `make reproduce-triple-carries` | Repeat the search, regenerate and compare both tables, and check the three-word and weighted estimates. |
| `make separated` | Compile the note on cancellations and carry failures. |
| `make reproduce-separated` | Regenerate the three tables, compare both enumeration orders and check the rate, carry and prediction bounds. |
| `make odd-queues` | Compile the note on odd ranks and carry-only failures. |
| `make reproduce-odd-queues` | Regenerate all three tables and check the queue certificate, rate bounds, true-depth census and four partner laws. |
| `make carry-windows` | Compile the note on cumulative ternary disagreements. |
| `make reproduce-carry-windows` | Regenerate and compare the three tables and verify digit readings, interval counts, the examples and the numerical cutoffs. |
| `make parity-residence` | Render the probability comparison and compile the parity note. |
| `make reproduce-parity-residence` | Regenerate and compare all three tables and run the rational and whole-word checks. |
| `make divisor-lists` | Compile the note on common divisors across progressions. |
| `make reproduce-divisor-lists` | Regenerate both divisor tables, compare them byte for byte and verify the arithmetic and rate bounds. |
| `make stride` | Compile the note on varying steps at rank two. |
| `make reproduce-stride` | Regenerate the 12 progression classes and verify the links, common rectangles, bit predictions and arithmetic inequalities. |
| `make recurrence` | Compile the note on simultaneous recurrence at rank two. |
| `make reproduce-recurrence` | Regenerate 192 groups of rank-two pairs and check the whole links, parity counts and asymptotic inequalities. |
| `make collision-energy` | Compile the note on collision energy and mixed projections. |
| `make reproduce-collision-energy` | Regenerate 672 moment entries and 216 matching arrays, compare both tables and check the estimates. |
| `make cross-histories` | Compile the note on simultaneous completion counts and matching multiplicities. |
| `make reproduce-cross-histories` | Regenerate and compare 919 moment entries and 468 matching counts, then verify the estimates. |
| `make stable-bands` | Compile the note on counting stable pairs in each loss band. |
| `make reproduce-stable-bands` | Rebuild and compare 612 moment entries and 78 directed counts, then check the bounds and deletions. |
| `make key-lists` | Compile the note on joint losses and recurring lists of complete keys. |
| `make reproduce-key-lists` | Rebuild the 243 three-key and nine four-key rows, compare both tables byte for byte and check the estimates and deletion rules. |
| `make joint-support` | Compile the note on aggregate support and simultaneous extensions. |
| `make reproduce-joint-support` | Regenerate the 126 overlap counts and check the table, shared signs and rate bounds. |
| `make family-frequency` | Compile the note on participation in conserved families. |
| `make reproduce-family-frequency` | Recompute and compare the 126 participation counts, then check the graphs and recurrence bounds independently. |
| `make triple-forms` | Draw the comparison of multiword relations and compile the note on conserved forms. |
| `make reproduce-triple-forms` | Rebuild and compare the 42 rectangle cases and the depth-257 estimates, then check the initial sums against short exact calculations. |
| `make rectangle-pairs` | Draw the two charts and compile the note on six words on a rectangle. |
| `make reproduce-rectangle-pairs` | Regenerate the 14 counts, the depth-19 seed and 248 valuation entries. Compare all three tables byte for byte and run the independent checks. |
| `make seven-returns` | Draw the two charts and compile the note on seven words across anchors. |
| `make reproduce-seven-returns` | Rebuild both extension tables, the depth-19 seed and the 120 valuation entries. Compare all four files byte for byte and check the counts and rate certificates. |
| `make grid-capacity` | Draw the comparison of grid bounds and compile the note on common choices. |
| `make reproduce-grid-capacity` | Regenerate the 45 grid counts, compare the table and check all cases and numerical margins. |
| `make bin-returns` | Render the two charts and compile the note on pairs across comparable bins. |
| `make reproduce-bin-returns` | Regenerate the 48 pair rows and 35 grid rows, compare both tables and verify the counts and constants. |
| `make pair-transfer` | Render the two charts and compile the note on transferring the capped estimate. |
| `make reproduce-pair-transfer` | Regenerate the 42 finite counts and 216 moment entries, compare both tables and check the binary fourth sums and all numerical margins. |
| `make terminal-cores` | Render the terminal survival chart and compatibility table and compile the note on large histories. |
| `make reproduce-terminal-cores` | Regenerate the 25 aggregate rows and independently check the histories, widths, maximum products and numerical margins. |
| `make window-fibers` | Compile the note on weak shifts and disjoint windows at a fixed history. |
| `make reproduce-window-fibers` | Regenerate and compare the 15 exterior counts, then check the rates, the mixed digit predictions and the example with nine different prefixes. |
| `make renewal-intervals` | Compile the note on the cumulative count with synchronized anchors. |
| `make reproduce-renewal-intervals` | Regenerate and compare the 15 interval counts and check the renewal bounds, local tables and exact terminal products. |
| `make translation` | Compile the note on common shifts, renewal records and the two remaining counts. |
| `make reproduce-translation` | Regenerate the twelve rows for four reduced-depth scans, compare byte for byte and run the arithmetic checks. |
| `make reading` | Compile the seven-paper reading guide for equation (14). Run `python3 src/check_reading.py` to reproduce the count in 32 bins. |
| `make filters` | Plot the rank gaps and the change of maximizer with tilt. Compile the note on anchor probabilities. |
| `make reproduce-filters` | Recompute and compare all five tables for the rank gaps, quotient tests and seventh moment. Run the numerical checks. |
| `make recurring` | Plot the ratio of unrestricted to accepted weights and compile the note on recurring signed differences. |
| `make reproduce-recurring` | Regenerate and compare the descent scan, depth-69 sixth moments at both biases and all 220 signed-pattern scans. |
| `make bins` | Plot the population bounds and compile the note on repeated patterns. |
| `make reproduce-bins` | Regenerate the eight pattern counts, compare them byte for byte and verify the population certificates. |
| `make scattered` | Draw the shared tail labels and compile the note on scattered bins. |
| `make reproduce-scattered` | Regenerate both incidence and pair tables, compare them byte for byte and run the new checks. |
| `make links` | Draw the projected residue counts and compile the note on Collatz links and high digits. |
| `make reproduce-links` | Regenerate all 68 groups, the depth-23 ternary fourth sums and twelve depth-17 sixth sums. Compare all three tables byte for byte and recompute the short binary and ternary checks. The full orbit takes about 13 minutes on two cores here. |
| `make completions` | Render the projection plot and compile the common completion set PDF. |
| `make reproduce-completions` | Recompute 40 finite projections, the binary primitive sum and the 128 valuation numerators through depth 236. Allow about 3 GiB of memory and tens of minutes. |
| `make anchors` | Plot the bit prediction inequality and compile the note on simultaneous translations. |
| `make reproduce-anchors` | Recompute the cells, cyclic arrays and depth-208 upper sums. Compare the three tables byte for byte and check short arrays and rank bounds directly. The two large computations can take tens of minutes. |
| `make compatible` | Plot the mixed-digit route and compile the compatible suffixes PDF. |
| `make reproduce-compatible` | Regenerate the overlap, mixed-grid, middle-word and valuation tables, compare them byte for byte and test short upper lists against direct correlations. The two long calculations can take several minutes each. |
| `make reproduce-balanced` | Regenerate the array, rank, path, suffix and comparison tables. Compare all five byte for byte, verify short arrays by exhaustive shifts and check the certificates. The rank calculations use two workers. |
| `make forecasts` | Plot the nine lifts and build the quotient forecasts PDF. |
| `make reproduce-histories` | Recompute the new cyclic arrays, the depth-124 upper lists and the six path tests. Compare the three archived tables byte for byte and cross-check the short arrays by direct enumeration. |
| `make histories` | Plot the minimum-weight thresholds and compile the surviving lifts PDF. |
| `make reproduce-quotients` | Recompute the exact and pooled histograms and the depth-122 kernel, compare both tables byte for byte and check the certificates. |
| `make quotients` | Plot the joint and grouped rates and compile the quotient populations PDF. |
| `make joint-product` | Draw the midpoint comparison and compile the joint product PDF. |
| `make lift-ranks` | Draw the cycle comparison and compile the PDF on the nine lifts. |
| `make carries` | Draw the terminal quotient comparison and compile the carry signs PDF. |
| `make shared` | Plot the effect of centering and compile the shared digits PDF. |
| `make reproduce` | Regenerate and compare the 150 computed tables, including the full profiles, then run the checks. The block orders, tilts and linear multipliers are fixed inputs. |
| `make increments` | Plot the contribution of new frequencies and compile the joint increments PDF. |
| `make common` | Plot the binary increments and compile the common-remainder PDF. |
| `make ninth` | Plot the collision counts and compile the ninth-moment PDF. |
| `make endpoints` | Plot the price bounds and compile the endpoint PDF. |
| `make lift` | Render the two panels of signed norms and compile the lifted path PDF. |
| `make cancellation` | Render the signed profile figure and compile the winding geometry PDF. |
| `make followup` | Compile the follow-up PDF. |
| `make synthesis` | Render the nine vector illustrations and compile the single-volume PDF using ReportLab and pdfLaTeX. |
| `make check-synthesis` | Build the volume, check source locators and PDF links, compare selected tables and replay the 140 strip contributors. This additional check needs PyMuPDF 1.24 or later and the archived source PDFs. |
| `make note` | Render the figures and compile all seventy-one research notes, the synthesis and the continuation summary. |

### Scattered runs and the sampling procedure

* The [driver](src/scatter.py) enumerates surviving length-$m$ words by lexicographic rank. It sets the high shell bit, checks the remaining eligibility conditions and iterates the actual quotient. The [shell table](data/scatter_shells.csv) distinguishes full enumeration from sampling with replacement using Python's random number generator seeded by $370000+m$. Each digest covers the accepted starts, quotients, terminal integers and retention indicators in draw order.
* The [counter](src/scatter.cpp) uses ordered pairs of starts in the exhaustive runs. Samples use different draw indices and retain repeated values drawn separately. The [run table](data/scatter_runs.csv) counts matching selections by how many distinct runs they hit, including the subsets with equal terminal integers and with both starts passing. These counts use the whole continuation. In the small shells $k=4,6$ are additional diagnostics.
* The [split table](data/scatter_splits.csv) uses the order obtained by writing positions in rows of 25 and reading down columns. For a fixed prefix of length $r$ from a zero-based cyclic start, each matching pair contributes $\binom{C-r}{k-r}$ completions. To get the collision ratio, multiply the total by $4^k$ and divide by $\binom{m-r}{k-r}$ and the number of ordered eligible pairs. This last denominator is $N^2$ on a full shell and $4096\cdot4095$ for a sample. The [figures](src/plot_scatter.py) use these integer counts.

### Agreement runs and simultaneous residue tests

* The [counter](src/run_agreements.cpp) and [driver](src/run_agreements.py) retain the exact integer state at the comparison time. The [joint table](data/run_joint.csv) separates agreement counts on bits and on aligned pairs of bits by terminal equality. Missing distinct-terminal counts above $m=28$ are unmeasured. The [projection data](data/run_projections.csv) give ordered collisions on every one- and two-letter selection. Equal indices represent one letter. The [window counts](data/run_windows.csv) use all cuts of the specified width.
* In the [moment table](data/run_moments.csv), `marked_sum` sums collisions over the selections and `marked_merged` gives the contribution of equal terminal values. `D_eligible` uses $|S|^2$ and `D_retained` uses $|G|^2$. `D_band` restricts to distinct terminals with $0.287<C/m<0.87$ and uses $|S|^2$, before applying the interval exclusions. The [checker](src/check_run_agreements.py) verifies the run formulas, exact rational margins, rotations and small scans. The [figures](src/plot_run_agreements.py) use floating point for display.

### Comparing the same two continuations

* The [driver](src/continuation_pairs.py) sets all thresholds by integer powers. The [counter](src/continuation_pairs.cpp) partitions $S$ by the first continuation time at which the height from the original start falls below $-0.74m$. It iterates the full $4m$ steps for each eligible start.
* The [full histogram](data/continuation_pairs.csv) compares all $2m$ continuation bits for paths that never cross the floor. The [shorter histogram](data/continuation_late.csv) compares $J=\lfloor1.35m\rfloor$ bits for paths first crossing after $J$ and by $2m$. Both include ordered pairs, with equality of the two integers at the comparison time reported separately.
* In the [totals](data/continuation_totals.csv), `energy_per_retained_pair` averages the product over the retained pairs. Both `middle_per_eligible_pair` and `late_middle_per_eligible_pair` divide their weighted counts by $|S|^2$. The [verifier](src/check_continuation.py) uses integer comparisons for the two entropy tests. The [figures](src/plot_continuation.py) use floating point for display.

### Four-block counts and signed changes

* The [counter](src/four_block.cpp) lifts each surviving first word to the shell by setting its next bit to one. It iterates the integer even after a later failed prefix for the final weight test. The [driver](src/four_block.py) calculates the cutoffs with integer powers, checks the previous window counts and compares direct enumeration through $m=15$.
* The [shell table](data/four_block_shells.csv) includes exact counts through four blocks. The columns `low2`, `low_heavy` and `low4` are $|S|$, $B_m$ and $|S\cap S_{4m}|$. The [groups](data/four_block_groups.csv) separate the weight at $2m$. Rates and uniform-address means are rounded for display.
* For the [steps](data/four_block_steps.csv), `assigned_ones` counts the next odd inputs. The two numerators are $2^{2m-j}K_j$ and $2^{2m-j}(K_{j+1}-K_j)$. The [verifier](src/check_four_block.py) checks the exact recurrence and the [figure script](src/plot_four_block.py) plots the signed and positive changes at $m=34$.

### Recurrence across resolutions

* The [clock calculations](src/resolution_profiles.py) give [nine profiles](data/resolution_profiles.csv) per unit of component mass. The [checker](src/check_resolutions.py) uses independent quadrature, checks the slopes and inverse radii, verifies 2,970 intervals and compares a fixed packing with 77,616 sublist optima.
* The [two-sided counter](src/resolution_cuts.py) partitions the ternary cylinders and counts the binary words that pass any cut. The [three counts](data/resolution_cuts.csv) distinguish the actual union, the sum over cuts and the sum over individual inverse words through length 18. The checker directly enumerates every joint residue through length 7, verifies the entropy calculations and checks actual growth on 32,766 complete-segment examples.
* The [integer scan](src/resolution_scan.cpp) uses cached maxima and stopping times through $2^{20}$ to skip certified tails. It reports [24 height shells](data/resolution_scan.csv) and [the five late arrivals](data/resolution_late.csv) needed for the exact maximum. Its two cache arrays use about 12 MiB. The checker recomputes the scan without caching through $2^{16}$ and compares the compiled code at five cache settings.
* The [figure script](src/plot_resolutions.py) illustrates the ordered selection, the two endpoint lifetimes, the shift in the clock profile, overlap between cuts and the latest visits by height.

### Targets near powers of three

* The [ternary counter](src/phase_lifts.cpp) stores the permitted next digits per binary residue. It counts complete digit strings at every even depth from 4 to 22 in [phase_lifts.csv](data/phase_lifts.csv). The [checker](src/check_phases.py) traverses short strings independently and verifies the rotation identities by integer comparisons.
* The [target generator](src/phase_targets.py) scans a trajectory beginning at $2^{60000}-5$. The [15 rows](data/phase_targets.csv) store just the exponents, counts and outward bounds on the starting intervals. The checker tests the exact heights, rounded slope and inverse choices, follows 45 individual lifts and compares 512 leaves on a smaller tree.
* The [figure script](src/plot_phases.py) draws the two rotations along a common path, the exact survival fractions on linear and logarithmic scales, and the matrix of inverse odd counts.

### Positive returns to the Collatz solenoid

* The [sieve](src/return_sieve.cpp) retains 41,347,483 prefixes at depth 32 and 132 classes modulo 243. It checks 45,998,820,999 surviving lifts for descent. The [log](data/return_sieve.csv) groups the counts by odd steps in the prefix. The `after_4`, `after_12` and `after_32` fields count lifts requiring more than that many jumps of twelve shortcuts. The final two fields give the maximum number of jumps and the least input attaining it in each row.
* The [checker](src/check_returns.py) compares 65,536 pairs with the exact transition law, tests 7,620 progression identities, reconstructs the inverse filter from forward words, rules out prefix duplicates via twelve possible larger intercepts and replays all row maxima. Its compiled mode compares the sieve with direct enumeration below powers of two with exponents 14, 16, 18 and 17 at four different splitting depths.
* The [figure script](src/plot_returns.py) draws the permissible grids, the remaining lift counts and the phase restriction. The checker also sums the shell bounds in Equation (49) with rational arithmetic and verifies Figure 3 by integer powers. The full descent verification is separate from the standard checks.

### The Collatz solenoid and its branches

* The [checker](src/check_solenoid.py) compares integer lifts for the constants 1 and 5 through ten bits, reconstructs 32,512 joint rank distances from lattice minors and verifies stationarity through four trits. It also tests both signs in 819 finite cells, 133,120 antipodal comparisons and 5,098 occupied cells in the integer argument.
* The [figure script](src/plot_solenoid.py) draws the affine map between the circles of periods 8 and 9 and counts the thirteen possible slopes at twelve shortcuts.

### How much of the scale interval survives?

* The [interval calculation](src/scales.py) uses the earlier [depth-150 origins](data/average_origins.csv) for [18 windows](data/scale_lengths.csv) on $[16,32]$ billion. The illustrative tolerances $1/50$ and $1/100$ are wider than in the asymptotic test. Lengths use units of $2^{-64}$ in $H$ after merging. The crossing column rounds down. The two pairs of bounds enclose the exceptional and component lengths.
* The [eight witnesses](data/scale_cover.csv) give their starting integers in hexadecimal. The [figures](src/plot_scales.py) show the measured fractions and the subintervals certified by those witnesses.
* The [scanner](src/scale_scan.cpp) exhausts the positive odd starts through $2^{40}$ to [odd depth 334](data/scale_survivors.csv) and the magnitudes of negative starts to [odd depth 333](data/scale_opposite.csv). Both splits use the same scanner. The [checker](src/check_scales.py) replays the lists, checks the integer cutoffs, integrates 22,494 cuts directly and tests all 510 nonempty words through eight bits. It checks 65,328 initial rows in the integer recurrence and the signed cycle contributions for the entire family $(s,M)=(3j,2j)$ with $j\ge200$.

### What the Collatz tensors measure

* The [generator](src/precision.py) computes [49 ordered pairs](data/precision_pairs.csv) at six odd steps and nine divisions. Each row includes the affine translations, endpoints, joint ranks and lengths of both shared addresses.
* The [four runs](data/precision_runs.csv) use a reproducible byte stream, with each byte reduced modulo three to select a tile. The columns `lower_exponent` and `upper_exponent` enclose the negative binary logarithm of the mean gap multiplied by the scale. The final column gives the integer part of the negative binary logarithm of the excluded interval length when the crossing moves from the first to the third odd state.
* The [checker](src/check_precision.py) enumerates small image groups, checks all positions for three-tile collisions, reconstructs the starts by inverse lifting and compares the summed boundary terms with the per-depth computation. It also compares the gap formula against direct clipping for 249 crossings and replays the 64,285 [surviving origins](data/average_origins.csv). The [figures](src/plot_precision.py) show both address trees on the same paths and exponent estimates at four depths.

### Averaging the same suffixes

* The [prefix scan](src/suffix_scan.cpp) records every odd origin through $10^{11}$ surviving the multiplicative prefix condition at 150 odd steps. The [sorted list](data/average_origins.csv) contains 64,285 starts. Both split choices use the same search code.
* The [calculation](src/average.py) builds [172 windows](data/average_windows.csv) with length $\lfloor M/40\rfloor$. Each row includes the number of visits, the scaled original and persistent averages, the number of persistent origins, the number of crossings at the left edge, the maximizing origin, its number of contributing offsets and the mean deficit. Columns ending in `_units` use units of $10^{-32}$. The two weight columns include the factor $H$ and are rounded down per term, then rounded down after division by the window length. The deficit is rounded down once after exact maximization. A zero maximizing origin denotes no available crossing.
* The [checker](src/check_average.py) intersects the origin sets directly and reconstructs reciprocal intervals by integer recurrence. It verifies all winners with narrower rounding intervals and confirms the two examples by exact rational boundary sums. The [three figures](src/plot_average.py) show the individual joins, aggregate weights and deficits.

### One integer in every row

* [Primary visits](src/suffix_cells.py) regroup the 140 archived paths at 729, 731 and 740. Each [entry](data/suffix_cells.csv) counts primary visits with a fixed integer, division count and odd count. Intermediate even states are excluded.
* The [record search](src/suffix_scan.cpp) prunes a binary residue class once a prefix has negative multiplicative log gain. It uses checked 128-bit arithmetic for large steps and aborts if the certified depth is exhausted. The [table](data/suffix_scan.csv) lists $d,s$, number of qualifying starts through $10^{11}$, least start and its terminal odd value at each populated pair. Matches at different depths can come from the same start.
* The [checker](src/check_suffix.py) tests rational thresholds, first passages through 15 bits and ternary enumeration through 13 odd steps. It rebuilds all 1,579 least starts and endpoints, the nine simultaneous suffixes at depth 265, all 2,927 primary counts and 1,500 paths from the 750-cell construction. The compiled check also compares four smaller searches with literal iteration.
* The [three figures](src/plot_suffix.py) show the largest primary count at a single integer per cell, the least starts at each depth and the gain and height rates of 83,987,887,551.

### Descent and recovery

* The [replay](src/recovery.py) reconstructs the 140 original inputs from the archived endpoint triples and keeps the hits at 729, 731 and 740. In the [table](data/recovery.csv), `low_before_k` is the minimum among all ordinary states before division count $k$. The next three fields give the first state, maximum state and number of visits in the first wrapped strip. The last four fields describe the entire trajectory, with peak position measured in divisions.
* The [witnesses](data/recovery_witnesses.csv) list all 1,569 links among the 140 original contributors. Each row gives a source, member, and one pair of removed and prepended division counts. For each resolution keep only sources and members that contribute there. The [covers](data/recovery_covers.csv) give the maximum number of eligible cells at each source budget and one attaining set of sources. Unused source slots are zero.
* The [independent checker](src/check_recovery.py) reconstructs the intermediate states from shortcut orbits. It checks the entropy and timing inequalities, terminating witnesses in five triangles, all 16,384 parity words at length 14, the rounded strip on 441 padded prefixes, the suffix links by odd parts, all 18 coverage maxima by explicit unions, the coupled recursion, the inverse transfer and removal of excess last divisions. These finite tests do not certify the limiting arguments.
* The [figures](src/plot_recovery.py) show the support lower bound, the trajectory of 36,211,143,151 and the family generated by 75,128,138,247.

### Where the Collatz island goes

* The [search](src/island_scan.cpp) groups low residues by weight and endpoint before advancing the high lifts. It bounds the time left after reaching the small range and checks any potentially large jump in wider arithmetic. Both full scans share the search code.
* The [reconstruction](src/island.py) inverts the [88 retained triples](data/island_endpoints.csv) and replays the full trajectories before the first 1. The [checker](src/check_island.py) independently inserts intermediate states after odd shortcuts, checks the strip by integer inequalities, verifies the address construction and tests terminating witnesses. It also checks all 30 covering prefixes at resolutions 729 and 767. The full-grid totals and approximate total step count are quoted from the source manuscripts.
* The [figure script](src/plot_island.py) plots only the 140 contributing paths. The raw even and odd counters are shown alongside the folded coordinates.

### Bin occupancy at entropy depth

* The [shared quotient search](src/bin_occupancy.cpp) branches on a common binary residue and checks overlap at one lattice point. The [driver](src/run_bin_occupancy.py) requests threshold 12 except at length 52, where it requests four. A zero in the last occupancy column of the [table](data/bin_occupancy.csv) means the threshold was never reached.
* The [checker](src/check_bin_occupancy.py) verifies the geometry, witnesses, conditional moments, six pruning examples, same-tuple translations at two reduced depths and numerical margins. With `--compiled` it independently repeats the length-52 exclusion by reading parity from the remaining link and compares 211 threshold searches with direct enumeration through length 22.
* The [depth-26 calculation](src/occupancy_seed.cpp) uses [integer weights](src/occupancy_seed.py) and two cyclic transforms to compute the [26 valuation contributions](data/occupancy_seed.csv). The [price checker](src/check_occupancy_seed.py) checks the arithmetic limits and propagates this bound through the [depth-257 lists](data/form_rank.csv). Regeneration also checks direct quadratic correlations at five smaller depths.

### How much probability must recur?

* [The calculation](src/aggregate_mass.py) intersects masks of eligible targets and sums the conditional law of two references at the same quotient. The [60 rows](data/aggregate_mass.csv) give probabilities and expected rank counts in trillionths, with inverse threshold zero for the positive-side limit.
* [The independent check](src/check_aggregate_mass.py) uses whole words, explicit sets and ordered reference partners. It verifies all 780 entries after the indices and the numerical margins in the note.
* [The entropy-depth check](src/check_aggregate_depth.py) exhausts the prefix residues and suffix classes at the 31-position cut, counts the paths separately by height and checks the three witnesses by iterating the shortcut Collatz map. Factoring at the cut avoids storing the Cartesian product.

### Two ratios at one reference quotient

* [The calculation](src/reference_ratios.py) gives [120 rows](data/reference_ratios.csv) for four graphs, five withheld lengths and six thresholds. Entries after the three indices are rounded in trillionths. Inverse threshold zero means the limit at fixed size.
* [The independent check](src/check_reference_ratios.py) uses whole words, explicit face sets and ordered continuations. It verifies all rows, the nine-bin example, the return margins and the finite entropy bounds against 15 [previous costs](data/matched_carries.csv).
* [The construction checks](src/check_reference_addresses.py) cover the local arithmetic and phase intervals, all 8,190 addresses through 12 blocks and 40 small message laws. The unbounded construction is proved symbolically.

### Global arithmetic compatibility

* [Single-anchor precision](src/quotient_precision.py) computes [eight families](data/quotient_precision.csv). The [check](src/check_quotient_precision.py) verifies the local arithmetic, margins and whole-word disclosures for all 146,461 anchors in the first two rows.
* [Repeated splits](src/quotient_compatibility.py) give [12 rows](data/quotient_compatibility.csv) conditional on layer zero of the reduced fourth graph. The [whole-word check](src/check_quotient_compatibility.py) uses ordered pairs and exact reference counts.
* [Quotient comparisons](src/quotient_deficit.py) give [60 rows](data/quotient_deficit.csv) in trillionths. The [second calculation](src/check_quotient_deficit.py) runs with the whole-word check and sums positive and negative scores separately. The comparison uses the original pairs before hiding any trits. The repeated split table merges observations before drawing the pairs.

### Partner choices across bins

* [Switch counts](src/varying_partners.py) and the [independent verifier](src/check_varying_partners.py) give [cross-bin weights](data/varying_partners.csv) in trillionths. The verifier checks the rate margins and all 911 consecutive face inclusions in the first three graphs.
* [The fourth line](src/partner_witness.py) supplies [exact fractions](data/partner_witness.csv) for the grid example. The [whole-word verifier](src/check_partner_witness.py) checks all 1,905 inclusions, both faces, the full pool and all pairs of permutations of the two five-element sets. The line was selected by searching for repeated phase offsets and a large common pivot split. These weights are conditional on that line.
* [The construction checks](src/check_partner_construction.py) cover local link extrema, carry branches, the two phase adjustments, both limiting constants and small message laws. The proof for unbounded lengths is symbolic.

### Recurrence at the exact quotient

* The [block calculation](src/quotient_grids.py) gives [20 certified bounds](data/quotient_grids.csv) with explicit tilts. The [independent check](src/check_quotient_grids.py) uses inverse parity decoding and integer cyclic convolution. It also checks both record moments and the replacement bound on all 65,536 four-by-four relations.
* The [face calculation](src/quotient_faces.py) measures [local uniqueness and cross-bin recurrence](data/quotient_faces.csv) in three reduced terminal graphs. The [checker](src/check_quotient_faces.py) rebuilds whole links and counts ordered face pairs at each terminal cell. See [pages 27–29](output/pdf/quotient-grids.pdf#page=27) for the weights, units and limitations.

### Differences of packed trees

* The [generator](src/tree_differences.py) enumerates synchronized splits on the three reduced terminal lines. The [96-row table](data/tree_differences.csv) distinguishes a base admitting a tree, a sampled leaf lying in a tree, and the weight that can actually be packed. See [page 30](output/pdf/tree-differences.pdf#page=30) for the column definitions.
* The [checker](src/check_tree_differences.py) reconstructs whole links and enumerates four-element supports independently. It verifies the probabilities and spectra, checks 6,305,121 ordered pairs of small ternary trees and certifies the numerical thresholds. The [separate tail test](src/relaxed_tails.py) checks all 128 shifts in the length-100,000 example, including failure of the high quotient.

### Trees of common ranks

* The [generator](src/rank_trees.py) compares individual capacities with a simultaneous packing at the original inverse placement weights. The [table](data/rank_trees.csv) uses billionths for the eight columns after the identifiers. Maximum depth is an integer. See [page 32](output/pdf/rank-trees.pdf#page=32) for definitions.
* The [checker](src/check_rank_trees.py) rebuilds the whole-link tables and checks each allocated mass at the leaves and each required equal split. It also enumerates all 1,024 markings of a small tree under two weight profiles and verifies the full-depth numerical bounds by rational intervals.

### Matching the auxiliary histories

* The [search](src/search_matched_carries.py) finds a partial match at rank 18. The [generator](src/matched_carries.py) extends three lines into weighted graphs. The [table](data/matched_carries.csv) covers eight lengths and four thresholds on each line. The last ten columns use billionths, with definitions on [page 34](output/pdf/matched-carries.pdf#page=34).
* The [independent checker](src/check_matched_carries.py) reconstructs the quotients and common faces with whole links, enumerates subset sums, and checks the costs with rational entropy enclosures. The [arithmetic checks](src/matching_depth.py) verify the local branches, phase intervals and numerical bounds for Theorems 4–6 and Corollary 7. The asymptotic spacing argument has no effective starting length.

### Three readings of one terminal gap

* The [search](src/search_triple_carries.py) extends pivot comparisons to two further coordinates. The [generator](src/triple_carries.py) produces the [three simultaneous examples](data/triple_forks.csv) and [selected and original weights](data/triple_weights.csv). Columns ending in `_ppb` are contributions in billionths, rounded by rank. The final four columns give $\mathcal T$ in billionths of a bit.
* The [independent checker](src/check_triple_carries.py) uses rational bounds for the entropy constants, checks 486 combinations of residues and reference cells, reconstructs whole words at all four corners of a common face per example, and tests both continuations directly under the original key weights.

### Cancellations and carry failures

* The [two enumeration orders](src/separated_census.cpp) produce the [entropy-depth census](data/separated_census.csv) for lengths 8–34 and the [895 comparisons](data/separated_offsets.csv) with the recurring signed gaps. The [key calculation](src/separated.py) groups the [weighted results](data/separated_keys.csv) by cancellation count. Columns ending in `_ppb` give contributions in billionths before conditioning.
* The [checker](src/check_separated.py) verifies the rate constants, checks the trit inequality on 245,025 pairs of multisets, tests delayed carries and fixed-offset forecasts, and recomputes the key comparisons using literal faces and whole links.

### Odd ranks and carry-only failures

* [The generator](src/odd_queues.py) builds [256 potential values](data/odd_queues.csv), [36 rows for four sampling laws](data/carry_laws.csv) and [20 censuses at the true entropy depth](data/carry_triples.csv). For each number of sign disagreements the sampling table records the probability and the contributions to five means in billionths.
* [The checker](src/check_odd_queues.py) verifies the inequalities with rational enclosures, checks 48,620 equal-weight orbit pairs, reconstructs every exact-bin comparison through lengths 8–27 and checks every projection onto the nine varying sign ranks at each of 38 keys.

### Signed carry windows

* [The interval calculation](src/carry_windows.py) tests all 3,213 one- and two-interval masks on trits 16 through 32. The [51 summaries](data/carry_windows.csv) compare a prefix, the best single interval and the best union of up to two intervals. The [153 increments](data/carry_steps.csv) retain the actual carries before every possible start.
* [The terminal construction](src/carry_gadgets.py) gives [eight examples](data/carry_gadgets.csv) at the true entropy depth. [The checker](src/check_carry_windows.py) reconstructs the reduced-depth graph independently, verifies the full-depth cancellation examples, and checks 8,664 scalar trit readings on all ordered, nonzero same-bin gaps through lengths 8–20, trying every positive divisor.

### Parity and divisor proximity

* [The parameter search](src/parity_residence.py) computes [44 rows](data/parity_residence.csv). [The checker](src/check_parity_residence.py) certifies the continuous inequalities on 320 intervals and all 88 rate bounds with rational enclosures. It verifies the one-step feedback by 1,048,576 comparisons of genuine lifts.
* [Terminal projection](src/terminal_proximity.py) gives [608 rows](data/terminal_proximity.csv) on the length-52 graph at reduced depth 4. [The figure](src/plot_terminal_proximity.py) compares independent partners with conditioning on a common face. [The signed calculation](src/ternary_increments.py) tracks [15 digit increments](data/ternary_increments.csv). At digit 21, 392 of 400 raw comparisons in which both terms differed cancelled. The finite test establishes no asymptotic frequency.

### Common divisors across progressions

* [The rate search](src/divisor_rates.py) gives [31 rows](data/divisor_rates.csv) with separate witnesses for list size and collision probability. [The checker](src/check_divisor_lists.py) verifies all 62 witnesses by rational inequalities and checks the margins in the artificial comparison.
* [The finite experiment](src/divisor_lists.py) computes [494 histograms](data/divisor_lists.csv) from genuine length-52 words at reduced depth 4. An independent calculation uses whole words and explicit terminal cells to check 1,014 directed pairs and 866,378 common face incidences. The small example tests the counting method. The asymptotic estimates use the proofs in the note.

### Varying steps on Collatz lines

* [The generator](src/stride.py) searches four-term progressions in 11,433 genuine middle words at length 52 and reduced depth 4. The [12 rows](data/stride.csv) record the chosen starts, six shared offsets, exact quotient tests and results of the parity votes.
* [The independent checks](src/check_stride.py) use a search by endpoints, subset sums, whole links and explicit trials of both slope bits. They bound all seven window tests with rational arithmetic and check the count of 6,841 common rectangles.

### Simultaneous recurrence at rank two

* [The generator](src/recurrence.py) enumerates fine matching differences on the four layers of the length-82 example. The [192 rows](data/recurrence.csv) group directed pairs by shared choices, shift, signed gap and Hamming distance.
* [The independent checks](src/check_recurrence.py) enumerate admissible middle anchors, evaluate the quotient on all 900 terminal cells, test the rank-two relations and reconstruct the six multiplicities using whole links. They also verify the rational bounds, the 255 deletion thresholds, the nine population estimates and the adaptive probability calculation through seven bits.

### Collisions and mixed projections

* [The binary calculation](src/collision_moments.py) uses the common tilt 0.63088 and orders 2, 3, 4 and 6 up to depth 162. [The checker](src/check_collision_energy.py) uses the [integer sums](data/collision_moments.csv) to bound the growth rates, verifies all twelve loss cutoffs and tests the mixed projection and affine predictor estimates.
* [The example](src/collision_arrays.py) uses local integer link differences on a selected graph of 24 keys. The checker independently enumerates middle anchors, divides whole links to verify all terminal cells and reconstructs the [216 rows](data/collision_arrays.csv). It checks the 972 splits, single and joint energies, and both convolution sums for every total. The finite quotas omit the asymptotic stability and entropy tests.

### Signed differences across both triples

* [The matching counts](src/cross_histories.py) compare all six permutations after repeated deletions in the [78 directed settings](data/stable_bands.csv) at length 52 and reduced depth 13. In one example 31,010 pairs survive and 358 repeat their signature in remainder order. In each of the 15 nonempty settings, every pair has a unique signature in at least one matching. These are [finite diagnostics](data/cross_histories.csv). They omit the asymptotic entropy and sublist tests.
* [The moment computation](src/cross_moments.py) uses depth 202 for orders 7 through 10 and depth 96 for order 2. The [checker](src/check_cross_histories.py) uses the [integer upper sums](data/cross_moments.csv) to verify the rates by rational bounds. It also reconstructs the finite counts from whole links, checks the fibers for all 36 pairs of matchings and tests the normal calculations.

### Counting stable pairs by their projections

* [The directed count](src/stable_bands.py) uses the two length-52 histories at reduced quotient depth 13. In the first zero-loss band, 180 of 42,734 ordered pairs pass the first update under the strictest split quota. None survives repeated deletion. The [78 cases](data/stable_bands.csv) test common placements and directed splits. They omit the asymptotic sublist and entropy thresholds.
* [The moment computation](src/band_moments.py) generates [612 integer numerators](data/band_moments.csv) at orders 7 through 10 on a common set of sorted lists through depth 154. The [checker](src/check_stable_bands.py) verifies the recurrence and numerical margins with rational bounds, compares the directed counts to a separate enumeration by whole links, and tests changing supports on 45,360 marked deletion orders.

### Recurring lists of complete keys

* [The calculation](src/key_lists.py) measures the rectangles of each qualifying pair covered by any third key and by the best single third key. In the first half-threshold case at rank zero, 17,816 pairs have an extension everywhere and 16,882 have one fixed extension everywhere. The [243 rows](data/key_lists.csv) use the reduced depth 13, nine history and quota choices, three coefficient heights, three ranks and three thresholds. The columns are defined on pages 28–31. A separate `stable_lists` routine implements the sublist tests at explicit integer quotas.
* For the [two-by-two splits](data/key_grids.csv), every cross-pair must pass both half tests. Of 22,184 initial pairs in the first case, 17,044 extend somewhere, 6,707 extend everywhere and 6,215 have a single split covering all placements. Requiring an extension at each retained placement and retaining at least half of each pair's original placements leaves 16,960 pairs after repeated deletions. The finite tests omit the asymptotic quotas of Theorem 8.
* [The independent checker](src/check_key_lists.py) visits triangles and two-by-two splits of compatible whole-link tables. It checks the finite deletion counts using in-place removals, verifies the new projection cutoffs by rational enclosures and compares the sublist deletions with exhaustive subset searches.

### Joint support of two Collatz keys

* [The overlap calculation](src/joint_support.py) computes [126 rows](data/joint_support.csv) at length 52, weight 33 and reduced depth 13. Each row counts unordered key pairs, shared terminal choices, roots and rectangles separately. The capacity columns and fraction thresholds are defined on pages 23–25. The examples precede the asymptotic family splitting and recurrence tests.
* [The independent checker](src/check_joint_support.py) reconstructs quotient tables by whole-word division, tests link congruences and counts ordered changes explicitly. It verifies the single-step sign moment at all flip choices through three partners and the numerical bounds for up to seventeen partners by rational enclosures.

### Frequency of conserved families

* [The participation calculation](src/family_frequency.py) finds cliques of two, three and four mutually disjoint completing triples with identical sets of conserved forms on all pairs. The [126 rows](data/family_frequency.csv) count distinct keys, rooted rectangles, bins and incidences. Simultaneous support requires the same key on the same rectangle at all three ranks.
* [The checker](src/check_family_frequency.py) reconstructs the tables by whole-word division and counts participation using common neighbors. It checks the rates with rational bounds and tests the joint parity estimate on 800 small cases covering all offsets for five choices of slopes.

### Conserved forms on Collatz rectangles

* [The rectangle calculation](src/triple_forms.py) joins equal signed sums of relative remainders for two disjoint triples. The [42 cases](data/triple_forms.csv) use two histories at length 52, weight 33 and reduced depth 13, seven choices of quotas and size band per history, and three coefficient cutoffs. [The chart](src/plot_triple_forms.py) shows the first history at quotas $(6,6)$.
* [The checker](src/check_triple_forms.py) rebuilds the counts by whole-word division and link congruences. It verifies the rank-two example, the recovery argument in 195,776 graph and marking cases, and the rational bounds on the rates. The `--kernels` option also checks partial sums of sorted lists against direct cyclic correlations. Run `make build/height_kernels` first for this option.
* [The order-18 calculation](src/form_rank.py) uses the `--credit` mode of [the compiled kernel](src/height_kernels.cpp) to produce [272 entries](data/form_rank.csv) at 34 depths from 26 through 257. The calculation took about 19 minutes on one CPU here. It uses the earlier [depth-19 seed](data/rectangle_seed.csv) in the rate check.

### Six words on a rectangle

* [The rectangle calculation](src/rectangle_pairs.py) builds the [14 cases](data/rectangle_pairs.csv) for two six-word histories at length 52, weight 33 and reduced depth 13. In the first history at quotas $(6,6)$ and key sizes $[240,480)$, the common rectangle test removes 10.8% of shared root pairs and 33.6% of disjoint ones. These are selected examples with explicit quotas.
* [The checker](src/check_rectangle_pairs.py) verifies the bin sizes for all 144,055,800 profile words and reconstructs the two histories by whole-link division. It counts rooted rectangles directly by key pairs and checks the three cutoffs for differences between disjoint triples in columns `cross_6`, `cross_12` and `cross_18`. [The charts](src/plot_rectangle_pairs.py) distinguish the loss of pairs at a root from the count of all rectangles through it.
* [The order-18 calculation](src/rectangle_rank.py) generates the [depth-19 seed](data/rectangle_seed.csv) and the [upper estimates at 31 depths through 236](data/rectangle_rank.csv). Regenerating the latter took about 23 minutes on one CPU here. The checker verifies the numerical rates from the archived data with rational bounds.

### Seven words across anchors

* [The seven-word calculation](src/seven_returns.py) generates [72 rows](data/seven_returns.csv) at length 37, weight 24 and reduced address depth 4. For the first history, requiring four placements per used row and column and at least 32 placements in total leaves 24,232 ordered pairs after the intersection size test. Repeating the joint deletions leaves 13,860 keys. At one placement a single seven has 232 different anchors.
* [The six-word calculation](src/six_returns.py) gives [16 rows](data/six_returns.csv) for two histories. With the same quotas on the first history, 84.6% of pairs of distinct triples at a common placement are disjoint. The examples use selected histories and explicit quotas. They do not test the asymptotic population bound.
* [The checker](src/check_seven_returns.py) forms all 40,800 words, divides whole links into bins, reconstructs the placements and checks joint deletion directly. [The charts](src/plot_seven_returns.py) use the two archived tables.
* [The order-18 calculation](src/seven_rank.py) builds the [depth-19 seed](data/seven_seed.csv) and [upper estimates through depth 124](data/seven_rank.csv). The checker propagates the estimates through [the earlier table ending at depth 236](data/completion_rank.csv) and verifies the price bound by rational comparisons.

### Common choices on complete grids

* [The two-axis test](src/grid_capacity.py) counts ordered nines for four choices of length and reduced depth. [The table](data/grid_capacity.csv) gives the original counts, pair and nine grids, three upper bounds on the number of supported bases, the number of rectangle witnesses and the exact supported count. The first five counts after the requirements are repeated across requirements in the same bin range. The grid counts distinguish the base corner.
* At $(m,h,b)=(33,15,6)$, requiring two choices on the first axis and three on the second leaves 31,570,560 ordered nines. The recursive bound gives 6,779,052,000. Counting common rectangle witnesses gives 139,345,920. This last shortcut uses the two available first changes in the finite example.
* [The checker](src/check_grid_capacity.py) computes whole links and uses intersections of sets of individual words. The example checks the local pruning and upper counts at reduced depths. It omits the record, popularity and terminal deletion steps.
* [The general recursion](src/grid_support.py) takes a finite collection of partner sets on faces and returns maximal viable sets together with a scalar bound. Direct enumeration verifies it on 48 synthetic three-axis cases.

### Pairs across comparable bins

* [The pair enumeration](src/bin_returns.py) uses reduced address depths and exact signed histories. [Its 48 rows](data/bin_returns.csv) compare reference caps and repeated removals with and without fixing both words outside selected pieces. At $(m,h,b,C)=(25,6,4,10)$ the test using only full histories removes 91 unordered nines. Using all sets of pieces removes 421 in five passes.
* [The grid enumeration](src/return_grids.py) counts two-axis arrays at $h=15$ for $28\le m\le35$. In [the 35 rows](data/return_grids.csv), at $m=33$ exactly 2,368 arrays in bins of size 9 to 16 have a common pair and none support nine words. For bins of size 17 to 32, 2,940 arrays support nine words. These counts omit the later deletion tests.
* [The checker](src/check_bin_returns.py) uses complete words and all choices of base corner. It also checks the asymptotic numerical margins with rational bounds. The finite examples do not test growth at entropy depth.

### Seven remaining words

* [The pair counts](data/pair_transfer.csv) use seven choices of profile and reduced depth, each at six comparison caps. No words are removed to fit the cap. The finite test uses the falling factorial $(C-2)_7$ of the seven available slots at cap $C$. Counts are unordered nine-subsets. Multiply by $9!$ for ordered tuples.
* [The enumeration](src/pair_transfer.py) uses Kruskal trees on the history averages. The final five columns allow each edge to use its individual pair degree as well. At $(m,h,C)=(25,6,11)$ the first pass removes 2,032 of 9,738 nines. Five passes remove 4,733, with 4,312 in bins above the cap. [The checker](src/check_pair_transfer.py) filters whole surviving words, counts by pair membership and uses Prim trees with incremental deletions.
* [The moment code](src/transfer_moments.py) uses bias $0.63020$, a depth-20 seed and eight residue bits through depth 111. [Each numerator](data/transfer_moments.csv) has denominator $2^r 2^{42q}$ at depth $r$ and order $q$. The checker verifies both recurrences and all rate comparisons with rational arithmetic.

### Counting large histories

* [The scan](src/terminal_cores.py) extends the 37-step example from page 25 of [Weak shifts on one history](output/pdf/window-fibers.pdf) across all nine-element subsets of 85 surviving prefixes. The 90,576 anchored histories use 204 distinct nonempty terminal tables. The eight partners are in increasing first-link order. Multiply both tuple and pair totals by $8!$ to restore all orders.
* [The 25 rows](data/terminal_cores.csv) use illustrative thresholds $2^a$ and $2^b$ in blocks two and three. They give history, tuple and ordered-pair counts before deletion, after one pass and at stability. The columns ending in `quarter` and `half` restrict the stable counts to terminal widths at least that fraction of a bin. The last two columns count histories with a compatible product meeting the same thresholds and sum the squared largest product sizes.
* At four and eight choices, 180 of 7,524 histories survive further passes, carrying 6,246,324 of 10,378,161 ordered pairs. At four and sixteen, each surviving table has 240 entries, yet no four rows have sixteen common columns. [The checker](src/check_terminal_cores.py) uses a separate circular-arc count, single-entry deletions and all subsets of the rows. It also checks all witnesses on a three-bit cube and verifies the rate bounds with rational arithmetic.

### Weak shifts on one history

* [The scan](src/window_fibers.py) enumerates [all 15 nonempty masks](data/window_fibers.csv) at reduced depth $(m,k,h)=(20,13,7)$. Bits 1, 2, 4 and 8 release successive five-step blocks. The scan uses 881 capped words. It distinguishes the anchor and leaves the eight partners unordered. With all four blocks released, 9,181 of 3,053,546 decoder images cross the boundary between bins 0 and 80.
* [The checker](src/check_window_fibers.py) independently reconstructs the histories from five-bit words and verifies the exterior counts, the rate margins, the joint replacement identity and the two directions of digit prediction. It also checks all 2,187 shifts of the example at $n=9$ and every entry of the terminal diagram on page 25. At $(37,24,4)$, 31 of 480 nines have a common bin. The illustrative requirement of two choices in each varying block leaves 19, then 15, then 14.

### Synchronized intervals

* [The scan](src/renewal_intervals.py) uses [four reduced depths](data/renewal_intervals.csv) before selection. In `cut_mask`, bits 1, 2 and 4 select the cuts after 4, 8 and 12 odd steps. Each row counts both orientations. It requires the anchor record to agree, then tests common weights and the full integer differences at those cuts. At length 20 with all cuts, 42,577,920 ordered pairs of nines move on several intervals.
* [The local routines](src/renewal_core.py) enumerate exact and modular vectors, remove points of minimum degree and compute the terminal interval. [The checker](src/check_renewal_intervals.py) verifies the constants by outward rounding, checks the degree formulas against exhaustive subsets, independently counts the length-19 examples and recovers all 36 links in the four-bin example.

### Translation entropy

* [The scanner](src/translation_stats.py) enumerates all original profiles at four reduced depths before score selection. In [the table](data/translation_stats.csv), `range` takes values 0, 1, 2 for $(\log_2 s(t))/m$ below $0.29$, from $0.29$ up to but excluding $0.45$, and at least $0.45$. The `triples` column counts directed bin pairs with a shift transporting at least nine words, summed over profiles. The `pairs` column sums the falling factorial $(r)_9$ over these matches. The final four columns count pairs keeping or changing the specified record in every slot.
* [The checker](src/check_translation.py) verifies the renewal tails, entropy constants, the order-14 array and the changing weights at internal cuts. It also recovers the eleven links transported from bin 3 to bin 51 by $t=342692$ at $(m,k,h)=(20,13,7)$. This example precedes the full selection.

### Anchor probabilities

* [The scanner](src/anchor_filters.py) splits the original 220 scans by the first six parities. [Prefix contributions](data/anchor_prefixes.csv) use numerators over the same denominator within each pattern. [Full histograms](data/anchor_totals.csv) count anchors by total odd steps over all nine inputs. In the [ratio table](data/anchor_ratios.csv) the three omitted indices start at zero in the sorted list on page 3. Columns ending in `_e6` store ratios multiplied by a million and rounded down. The `through_148_e6` column omits totals above 148. Columns ending in `_ppm` or `_ppb` give shares of unrestricted weight in parts per million or billion, rounded down.
* [The quotient calculation](src/anchor_quotients.py) compares two-block transitions and direct enumeration on [five selected examples](data/anchor_quotients.csv). The columns `raw_live` and `raw_success` give rational probabilities under the original tilt before and after exact terminal equality. The `bridge` fraction uses sequential draws from the locally successful inputs. The `bin_raw` and `bin_bridge` columns also impose the signed interval. These examples test the recurrence and do not measure the prevalence of rejected quotients.
* [The seventh moment](data/anchor_moment.csv) uses the integer kernel code through depth 87. The [checker](src/check_anchor_filters.py) compares the polynomial signs over the full tilt interval, verifies the unique anchor of total 154, and checks the renewal, entropy and price constants with rational arithmetic. The proofs are in the [note](note/anchor-probabilities.tex).

### Recurring signed differences

* Build the [descent scanner](src/descent_scan.cpp) with `make build/descent_scan`. Run `python3 src/descent_scan.py --bits 26 --depth 2048` to repeat the [dyadic ranges](data/first_descent.csv). The `open` column counts starts without strict descent through the selected horizon. The scanner stops on integer overflow. The [checker](src/check_recurring.py) computes the height envelope with exact powers.
* The [sixth-moment tables](data/recurring_kernel.csv) use the existing integer kernel generator. The checker verifies the rates, numerical margins and small exact cases. `make reproduce-recurring` also scans all $2^{22}$ binary inputs for each of the [220 patterns](data/recurring_scores.csv) recurring in three bins of the previous lowered-depth example. Of 922,746,880 pattern and input pairs, 1,379 pass the nine individual weights and 660 belong to the specified bins and profile. This finite comparison measures the effect of keeping the anchor conditions.

### How many bins can recur?

* The [incidence code](src/bin_pairs.py) follows the same anchor through all blocks in [eight exact counts](data/bin_pairs.csv). At $(m,k,h)=(22,14,10)$, 32 bins have at least 17 hits. One pair difference appears in 28 bins. Among 1,424,566 nine-subsets, no pattern appears in more than three bins. All 220 patterns occurring in three bins come from the twelve shared tails in the earlier note. This is a lowered-depth example.
* The [checker](src/check_bins.py) verifies the [integer multipliers](data/bin_orders.csv) with rational bounds on the logarithms, including both endpoints and the kink of the entropy estimate. The [search](src/bin_orders.py) is optional and uses NumPy and SciPy. Run `python3 src/bin_orders.py > build/bin_orders.csv` to generate candidates after creating the build directory. The verified bounds and the [figure](src/plot_bins.py) use the archived choices.

### Scattered Collatz bins

* The [incidence calculation](src/scattered_bins.py) reconstructs each histogram from the exact product of prefixes and tails. The [18 rows](data/scattered_bins.csv) count changes of the prefix or the last seven bits, with the ordered ninth counts restricted to distinct sources.
* The [pair calculation](src/scattered_pairs.py) checks the exact collision quotient and 127,186 block transitions in [eight examples](data/scattered_pairs.csv). The same label difference is followed through every block.
* The [checker](src/check_scattered.py) verifies the rational margins, replays the order-nine correlation bound through depth 87 and tests the common moves and four corners. At $(22,14,10)$ the example on page 32 gives 106,440 ordered word rectangles and 88,872 distinct quadruples of bins. The depth is deliberately lowered from 20. The [figure](src/plot_scattered.py) shows all twelve tails shared by three bins.

### Collatz links and high digits

* The [link calculation](src/link_counts.py) checks 213,265 word and cut pairs, 16,388 splits, 4,097 adjacent exchanges and the recovery of the gaps in every length-15 word beginning with one. The [68 groups](data/link_counts.csv) compare the original residue counts with the convolution of genuine middle words and tails at fixed weights.
* [Ternary fourth sums](data/link_ternary.csv) record three pairs of phase seeds and the primitive sum through depth 23. [Sixth sums](data/link_sixth.csv) cover depths 1 to 17 for twelve probabilities with denominator 2,048. The [driver](src/link_ternary.py) uses the same seeds for both calculations. Divide the final column in either file by $2^{118}$ before including the error bounds on pages 21 and 28.
* The [segmented orbit](src/link_orbit.cpp) uses signed 128-bit intermediates and two threads. The [checks](src/check_links.py) verify the constants by rational inequalities, compare the short orbits with independent convolutions and count equal sums of pairs and triples for the length-12 example.

### Prefixes with a common completion set

* The [exact calculation](src/completion_cells.py) compares [40 projections](data/completion_cells.csv) with full enumeration, checking the high-digit convolution in each class. The example on page 8 lowers the entropy depth to show six digits at a small length.
* The [linear verifier and optional search](src/completion_dual.py) use [767 fixed multipliers](data/completion_dual.csv). Parameters are in millionths and multipliers in units of $10^{-10}$. Only the search requires SciPy. The certificate checks the upper levels for all fifteen possible numbers of windows.
* The [rank generator](src/completion_rank.py) continues the [valuation estimates](data/completion_rank.csv) by four stages. The [checker](src/check_completions.py) verifies the overlap with the earlier table, the new tilt, the projection rates, the comparison exponents and the combined price.

### Translations at one anchor

* The [integer calculation](src/anchor_cells.py) checks the [nine examples](data/anchor_cells.csv) and every bin across 385 cuts. It records whether the fixed set of completions is injective and checks four integer localizations. A value of $-1$ marks an omitted local sum.
* The [prediction certificate](src/anchor_votes.py) checks all eleven lower bounds on $[0,1]$ by Bernstein subdivision, then runs the backward height estimate and checks both conditional improvements.
* The [verifier](src/check_anchor.py) combines the [twelve cyclic array bounds](data/anchor_arrays.csv), [thirty schedules](data/anchor_orders.csv) and [96 valuation numerators](data/anchor_rank.csv) with the earlier inputs. The [array generator](src/anchor_arrays.py) and [rank generator](src/anchor_rank.py) use the existing C++ workers. The [optional schedule search](src/anchor_orders.py) uses SciPy.

### Compatible suffixes and the exact quotient

* The [path calculation](src/compatible_paths.py) records [153 overlap checks](data/compatible_overlaps.csv) and [170 mixed cells](data/compatible_grid.csv). The [verifier](src/check_compatible.py) checks all cuts against direct iteration at 708 signed addresses and follows an adaptive rule to seven final moduli.
* The [middle-word calculation](src/compatible_middle.py) compares the [translated intersections and direct counts](data/compatible_middle.csv) at every address in seven finite cases. It checks injectivity of the signed difference list at each chosen modulus.
* The [staged correlation calculation](src/compatible_kernel.py) keeps six valuation classes and the remaining multiples of 64 at each sampled depth. The [252 upper numerators](data/compatible_kernel.csv) have denominator $2^r2^{42q}$. The [30 rational schedules](data/compatible_orders.csv) use the depth-87 order-nine estimate. Only the [optional schedule search](src/compatible_orders.py) needs SciPy. The price uses the depth-190 order-18 calculation and the earlier depth-124 certificate.

### Quotient forecasts and the suffix tests

* The [forward calculation](src/balanced_paths.py) produces [42 lift rows](data/balanced_paths.csv) across 15 cases, with scores before and after normalizing the high bits. The [suffix calculation](src/forecast_tail.py) produces [45 tests](data/forecast_tail.csv) of a binary prefix against a ternary residue. The [verifier](src/check_balanced.py) also checks all ten restarts on the complete tree at $(9,6,4)$ and compares the suffix maxima with direct enumeration. Counts and residues use integers. Logged scores are floating-point diagnostics in natural units.
* The [comparison program](src/balanced_model.py) uses only integers and rational enclosures for the [finite lower bounds](data/balanced_model.csv) in the modified model.
* The [array driver](src/balanced_arrays.py) adds [29 upper sums](data/balanced_arrays.csv) using the [cyclic array program](src/history_arrays.cpp). At even orders it fixes the first shift at zero and sorts the rest. The [30 fixed schedules](data/balanced_orders.csv) use the same scales as the earlier schedules. Only the [optional search](src/balanced_orders.py) needs SciPy.
* The [rank calculation](src/balanced_kernel.py) propagates 128 residue classes at orders 17 and 18, and 64 at order 19. Each of the [315 numerators](data/balanced_kernel.csv) uses denominator $2^r 2^{42l}$ for depth $r$ and order $l$. The rate and price checks use rational bounds.

### Surviving lifts and repeated imbalances

* The [path enumeration](src/survivor_paths.py) produces [six finite checks](data/survivor_paths.csv). The first three depths are deliberately shallow. The last three are at entropy depth. Only $(19,12)$ lies in the asymptotic weight interval. The counts are integers and the illustrative entropy columns are rounded to eight decimal places. At $(m,k,h)=(12,8,5)$ the history ending at address 6497 has seven positive distant-pair sums above threshold. At level 8 the ordered sum in units of $2^{2(8-n)}$ is $4$ and restricting the same summands to the final eight lift indices gives $-8$.
* The [array program](src/history_arrays.cpp) fixes a zero-sum representative of each translation orbit. The [generator](src/history_arrays.py) computes [107 upper bounds](data/history_arrays.csv) with a final denominator of $2^{62}$. The [30 schedules](data/history_orders.csv) use fixed rational mixtures. Divide the multiplier and mixture columns by $10^8$ and the tilt by $10^7$. The [optional search](src/history_orders.py) requires NumPy and SciPy.
* The [rank calculation](src/history_kernel.py) uses 64 residue classes and 64 bins per doubling. The [105 numerators](data/history_kernel.csv) have denominator $2^r 2^{42\cdot17}$ at depth $r$. The [verifier](src/check_history.py) checks the numerical bounds with rational enclosures. It also tests the sign reversal directly and checks the stopped inequality on a tree of unequal depths.

### Quotient populations and the terminal cut

* The [counter](src/quotient_populations.py) produces [two histograms](data/quotient_populations.csv) on each of 22 selected profiles at minimum final weight. At interior cuts the weight is the minimum plus the `extra` column, capped at the final weight. `viable` counts initial differences admitting at least one completion. `peak_exact` and `peak_pooled` count distinct multisets at the busiest cut. For each `size`, the last columns count word–lift anchors and pooled words, respectively. At length 170 the exact histogram contains more than $3\cdot10^{36}$ anchors and the largest fiber has size two. These data cover selected profiles through 190.
* The [schedules](data/quotient_orders.csv) use the [earlier array bounds](data/height_pressure.csv) and the earlier order-two certificate. Divide the two `e8` columns by $10^8$ and the `e7` column by $10^7$. The [optional search](src/quotient_orders.py) uses NumPy and SciPy. Verification uses rational inequalities and requires neither package.
* The [depth-122 calculation](src/quotient_kernel.py) uses the [C++ kernel](src/height_kernels.cpp) with 128-bit rank counts. The [103 numerators](data/quotient_kernel.csv) at tilt 0.5997 use denominator $2^r 2^{42\cdot17}$ at depth $r$. The [checks](src/check_quotients.py) verify the renewal, rates, schedules, opening restrictions, exclusions for earlier parities, two quotient histograms by direct enumeration, the carry and sign formulas, the seven terminal cut locations at length 19 and all 63 earlier profile moments.

### Joint products and height-dependent cuts

* [Profile counts](data/joint_profiles.csv) cover all 63 nonempty weight profiles for six partitions at $(m,k,h)=(19,12,18)$. The [counter](src/joint_profiles.py) uses stars centered on slot 1, includes repeats and tests integer equality both by carrying the quotients and by collecting complete constants. At cut 10 and weight 9, the product counts 1,670,295,680 ordered tuples. The exact count is 2,000.
* [Block schedules](data/height_orders.csv) give rational mixtures for 5 through 19 early blocks and the terminal block. The [array generator](src/height_pressure.py) computes the [120 short averages](data/height_pressure.csv) for orders above two. Divide the schedule's gamma and mixture columns by $10^8$ and its tilt column by $10^7$.
* [Kernel numerators](data/height_kernels.csv) use denominator $2^r 2^{42q}$ for depth $r$ and order $q$. The [C++ computation](src/height_kernels.cpp) starts at depth 19 with integer convolutions for slopes $3^l$. It propagates upper lists through the two possible changes of slope. The [generator](src/height_kernels.py) sums the sorted powers, and the [checker](src/check_height.py) verifies recurrence rates, schedules, the price calculation, both obstruction examples and short exact comparisons.

### Simultaneous windows and shift moments

* The [cycle table](data/lift_cycles.csv) gives individual edge counts, their product over the first eight edges and the count with all nine steps summing to zero. The [counter](src/lift_cycles.py) splits the edges into two groups and matches opposite sums. These are homogeneous congruence tests with a tolerance. At length 420 the count falls from 4,289,924,925 to 1,555 when the cycle closes.
* The [shift table](data/shift_shells.csv) records the integer upper numerators of equation (22) by order and valuation. Class 24 denotes the zero low shift. The [generator](src/shift_shells.py) sorts the two lists from the [integer convolution](src/carry_pairs.cpp). The [checker](src/check_lift_ranks.py) verifies the rational bounds, enumerates all nine-vertex partitions and checks the predicted digits on all pairs and windows in 11 actual fibers at $(m,k,h)=(12,8,5)$. It also recomputes the two-window example at $(12,8,10)$ on page 19 and checks the three-block product at $(14,9,13)$ against a direct count.

### Carry signs and terminal data

* [Orders, tilts and depths](data/carry_orders.csv) are fixed inputs. The [array calculation](src/carry_pressure.py) uses [integer autocorrelations](src/carry_pairs.cpp) for two columns and exact shift multiplicities for the other orders. In [the certificate](data/carry_pressure.csv), rows 0 through 19 bound averages before taking logarithms. Row $-1$ gives the binary primitive fourth moment of the rounded density.
* [Terminal arrays](data/terminal_arrays.csv) compare parity XOR, low cyclic sums and the full integer quotient for 20 suffix families. The [counter](src/terminal_arrays.py) omits equal column shifts. The last two columns require nine distinct rows, counted as unordered subsets.
* [The ternary table](data/strip_moments.csv) records [root seeds](src/strip_certificate.py) and the [segmented orbit computation](src/strip_moments.cpp). Divide the numerator by $2^{118}$ and include the error allowance on page 20. The [checker](src/check_carries.py) verifies the rates with rational bounds and runs independent tests of the arrays, the terminal equations and the separation identities.

### Shared digit data

* [Block orders and tilts](data/shared_weights.csv) are the fixed inputs to the certificate for (11). The [checker](src/check_shared.py) uses rational logarithm enclosures for the fifteen gains, the sign of every height coefficient, the disagreement threshold and the price. It also checks small translated arrays, offset errors, the tilted probability law, exact address intervals and conditional type counts.
* [Primitive fourth moments](data/trit_fourth.csv) list two complex seed roots and an integer numerator for each ternary depth. The [seed generator](src/trit_certificate.py) uses rational bounds on trigonometric series. The [orbit counter](src/trit_fourth.cpp) uses 59 fractional bits and stores half the unit frequencies, reconstructing the rest by conjugation. Divide the numerator by $2^{118}$ and apply the fourth-root error bound on page 15 before using it as an upper estimate.
* [Disagreement counts](data/shared_digits.csv) are totals over all common differences for ordered distinct lifts. The [generator](src/shared_digits.py) groups the actual hits by their lists of input representatives. An empty histogram has a zero-count row. The [centered table](data/centered.csv) uses the [degree-nine coefficient calculation](src/centered.py) on page 13. Divide the signed and absolute numerators by $2^{n+9(n-i)}$ for their respective averages. Divide the uncentered count by $2^n$. These finite diagnostics omit the mixed-relation filter.

### Joint increment data

* [Primitive Fourier moments](data/primitive_moments.csv) give integer enclosures for the contribution from frequencies prime to three. The [generator](src/primitive_moments.py) lowers each probability to a multiple of $2^{-64}$ at every iteration. Divide `primitive_numerator` plus or minus `error_numerator` by `denominator`. The [checker](src/check_increments.py) separately sums the infinite gap law over residue classes through four trits and verifies the rate inequalities using rational arithmetic.
* The [frequency counter](src/rotation_counts.py) records [ternary rotations](data/ternary_rotations.csv) for Lemma 5 and [binary rotations](data/rotation_counts.csv) for Lemma 9. Column `close` counts positive differences that can fit into the same phase interval after rotation. One plus this count bounds the occupancy. These are finite checks of the spacing formulas. The binary table includes two weights at $m=1024$.
* The checker replays both block factorizations and every low-shift group at lengths 10 to 14. It also reconstructs the full difference classes from the shifted suffix sets at five small parameter choices.

### Common-remainder data

* [Search counts](data/common_search.csv) give the number of nodes visited and retained at each depth. The [driver](src/run_common.py) runs the [search](src/common_remainder.cpp) on all 20 admissible pairs at lengths 85 through 122. Mode 1 requires a shared remainder on the prefix grid. Mode 2 checks individual intervals and keeps the same graph test. The [checker](src/check_common.py) independently rebuilds both trees at 85 and 87 and the two prefixes from the example at 122.
* [Binary moments](data/remainder_branches.csv) use the [integer difference counter](src/remainder_moments.cpp) and [profile generator](src/remainder_profile.py). Columns `p0` through `p8` store the even terms before binomial coefficients, as specified on page 18. At $(30,19)$ there are 1,900,411 representatives and 17,103,699 differences.
* [Suffix tests](data/remainder_cuts.csv) compare the interval, residue, quotient and exact conditions at each cut. At $(19,12)$ and cut 9, their respective ninth moments are 679,583, 82,844, 82,735 and 12,342. The checker independently tests the translations at lengths 12 and 14.

### Ninth-moment data

* [Class sizes](data/entropy_fibers.csv) come from the [inverse address counter](src/entropy_fibers.cpp). A separate [forward counter](src/entropy_lifts.cpp) records [integer lift masks](data/entropy_lifts.csv) at the entropy depth. Folding the masks modulo $2^{m-h_*}$ and merging gives the same histograms. At $(41,26)$ there are 1,899,374,829 rows and $T_9(38)=3,199,901,349$. The largest class has size three.
* [Candidate inputs](data/entropy_witnesses.csv) cover all 430 classes of size at least nine at $(41,26)$ and the coarser depth 31. The [checker](src/check_ninth.py) replays every input and tests every pair using the smallest representative of each row. Of 700 unordered nine-element subsets, none satisfies all 36 inequalities.
* [Modular distance certificates](data/separation.csv) from the [Euclidean algorithm](src/separation.py) prove the prefix separation test in Proposition 6 at 15 parameter choices. At $(16384,10338)$ it saves 296.976 bits in the upper bound for $\log_2 T_9$ over using only the number of lifts. This is a bound without enumerating the endpoints.
* [Surviving nodes](data/entropy_sieve.csv) give the [search](src/entropy_sieve.cpp) counts after each low bit. The [driver](src/run_sieve.py) selects all admissible pairs through 114 with room for nine rows. Mode 0 tests distinct rows and mode 1 also uses graph coloring for the weaker requirement $\Psi>1$. A [separate Python recursion](src/check_sieve.py) verifies the profiles at lengths 60 and 85.

The search uses signed and unsigned 128-bit arithmetic. In the reported searches $D\le 3^{72}<2^{115}$, $D<2Q$ and $H=2^h\ge Q/64$. Each lift index is below 128. The offsets $\rho$ of (15) lie between $-D$ and $24D$, so the product $\operatorname{core}(\Delta v)|\Delta\rho|$ is less than $128\cdot25D<2^{127}$. The program divides before comparing with the smooth part of the input difference. Binary long division avoids forming $QHv$. After $i$ shortcut steps the unsigned state retains at least $128-i$ correct low bits, enough to determine every subsequent parity through step 114.

### Endpoint certificates and collision data

* [Prefix bounds](data/prefix_bounds.csv) give $a,b,h,b_h$, the cut, grid precision and the row union bound for each pair. The [generator](src/endpoint_arcs.py) checks an integer inequality before accepting each bound. Floating-point estimates only choose which grids to try.
* [Interval peaks](data/endpoint_arcs.csv) give the 1,577 weight classes used by the nonzero depths. The [counter](src/endpoint_arcs.cpp) computes the largest circular window sum on a grid. Interval arithmetic bounds the rounding error for every word. The [checker](src/check_endpoints.py) recomputes all window widths, counts, exponents and price margins. Run `make reproduce-endpoints` to regenerate the peaks themselves.
* [Endpoint collisions](data/endpoint_collisions.csv) count nonempty classes by occupancy at the entropy depth. The [counter](src/endpoint_collisions.cpp) compares the formula and the shortcut recurrence on each word before merging equal endpoints. At $(38,24)$ the 257,975,159 distinct endpoints give 257,551,471 singleton classes and 211,844 doubletons modulo $2^{36}$. Their ninth moment is 366,015,599.

### Dyadic and ternary data

[Lifted profiles](data/lifted_profile.csv) give the projected and residual differences on the full sets at $(10,7)$ and $(19,12)$. The [counter](src/lifted_ranks.cpp) takes the smallest initial representative per endpoint and correlates integer masses with the continuation indicator. The [generator](src/lifted_profile.py) folds pairs of children and subtracts before computing moments. For either vector, divide the maximum by `denominator` and the sum of powers of order $a$ by $2^j$ times `denominator` to the power $a$ to obtain the normalized moment. The [checker](src/check_lift.py) verifies consistency with the original data and tests direct ternary averaging independently of the transform.

### Cancellation and all-shift data

* [Signed profiles](data/signed_profile.csv) record the differences $d_j(z)=c_{j+1}(z)-c_{j+1}(z+2^j)$ before multiplication by $2^{j-m}$. The column `delta_at_prefix_one` uses the prefix $3^k\bmod 2^j$ of the shift for $u=1$. The field `unsigned_sum` adds absolute values before combining endpoints, and `abs_sum` does so after cancellation. The last two columns sum the second and 32nd powers of $d_j$.
* [Large intersections](data/large_intersections_19_12.csv) count all ordered intersections above two thirds of the source rank, taking one source per pair of equivalent shifts. The [counter](src/large_intersections.cpp) uses a difference index to find surviving groups of at most three entries. The [checker](src/check_cancellation.py) bounds unreported intersections by their remaining first moment and checks both price intervals with rational arithmetic.

### Follow-up data

* [Weight bounds](data/weight_bounds.csv) list every admissible pair through $m=365$. The `certified_by` column gives the first successful test, or `unresolved` under those tests. The endpoint certificates settle the last pair. With $a=|A_k|$ and $b=|Y|$, `moment` tests $a^{32}b<2^{30m}$, `wire` tests $a^{48}<2^{44m}$, and `power` tests $a^{48\cdot95}b^{96}<2^{45\cdot95m}$. The [generator](src/weight_bounds.py) counts suffixes backward and uses integer powers. The [checker](src/check_overlap.py) counts them forward and verifies the inequalities with rational bounds on logarithms.
* [Rank profiles](data/rank_profile.csv) give the minimum, maximum, value at $u=1$, and exact sum of 32nd powers of the pair counts $c_j(z)$ in Section 7. Multiply each count by $2^{j-m}$ to get its conditional mean rank. [The counter](src/rank_prefix.cpp) uses cyclic convolution with a check on the modulus and direct counts at three addresses for full profiles. At $m=30$ the last parity bit is free. A length-$2^{29}$ transform modulo 3221225473 recovers both equal children. The first 22 levels are independently recovered modulo 998244353. [Python](src/rank_profile.py) evaluates all powers with unbounded integers.
* [Overlap histograms](data/overlap_19_12.csv) record the [counter's](src/overlap_counts.cpp) parameters followed by coset frequencies and ordered intersection counts by source rank. Rows marked `column_bound` use a certified upper bound from the autocorrelation of $X$. All other intersection sizes are exact. The checker evaluates equations (3)–(5) by rational arithmetic.

### Original data

* [Window counts](data/window_counts.csv) cover $8\le m\le34$. The first two counts are the numbers of starts staying at or above their initial value through $m$ and $2m$ shortcut steps. The last two restrict to the minimum admissible first weight $k_{\min}=\lceil m/\alpha\rceil$. The code enumerates first words by lifting one input bit at a time. A separate direct scan checks all counts through $m=18$.
* [Upper-bit counts](data/address_counts.csv) cover $8\le m\le22$. For each $u$, $h_u$ counts the length-$2m$ words with those upper bits and $3^{k_j}\ge2^j$ at every prefix. The columns give the total across $u$, the count at 1, extrema, an upper-bit value attaining the maximum, the mean, the maximum divided by the mean, and the 32nd root of the mean of $(h_u/\bar h)^{32}$. The last three columns are rounded.
* [The all-address counter](src/address_moments.cpp) correlates the multiset of first endpoints with the set of permitted second residues for each first weight. It uses exact cyclic convolutions modulo 998244353. Each output count is at most $2^m$, smaller than the modulus. Dynamic programming verifies the totals. Direct enumeration verifies all upper-bit choices through $m=10$ and four choices thereafter.

At $m=34$, the observed two-block count is 21,205,363 against a mean of 21,202,093.81. The mean here is a combinatorial identity. The closeness of one prescribed value to it is finite evidence only.

## Cite this repository

If you use this software or code in your research, please cite it as follows.

### BibTeX

@software{johnjanik/ATG_Collatz,
  author       = {Janik, John A.},
  title        = {{Arithmetic tensor geometry and Collatz}},
  year         = {2026},
  version      = {v1.0.0},
  publisher    = {GitHub},
  url          = {[https://github.com/johnjanik/ATG_Collatz](https://github.com/johnjanik/ATG_Collatz)}
}

