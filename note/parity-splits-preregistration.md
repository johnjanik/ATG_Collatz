# Preregistration for repeated conditional parity imbalances

Base revision 5bb681ca42f2b130c7fd96084e53d63b38df6683, *Exceptional matching words*, Equation (21) on page 19. This plan precedes the new counts. Earlier published shells at 25, 27 and six lengths from 31 through 41 are prior information. The previous study also published word occupancies for 32, 36, 38, 40. Use them as cross-checks. Do not call these four lengths independent replications.

## Hypothesis

I conjecture that the population Q_m in (21) decays exponentially. On longer windows at feasible shell sizes I expect measurable apparent recurrence from thin conditional samples. It should weaken substantially when late levels are removed. There may be a residual excess on later windows because different starts can merge into the same integer history. These finite diagnostics cannot settle the conjecture.

## A. Original blocks

Run every even m from 26 through 42. Use all starts in S and all eight blocks of the cited paper. Keep exact integer iterates, one count per original start even after mergers. For a block of length ell beginning at bit a of the 2m-step continuation, only use starts whose past continuation weight plus 2m-a is at least k. Fix eligibility before reading. At a node with even and odd child occupancies u,v, mark a visit when 12v > 13u. Read the first ceil(24 ell/25) positions in each order, left to right and right to left. Require at least ceil(ell/25) marks per reading. Count the intersection on the same start and block. Sum over blocks and divide by N=|S| for Q_m. Report also the high subset using the same probabilities. The largest block is too short to require two marks.

1. All original joint counts vanish at each even m from 32 through 42. At least one of 26 and 28 has a positive joint count.

## B. Repeated marks

Use m=32,34,36,38,40 and the first and last 26 continuation bits separately. Use the same eligibility rule at the left edge of each window. These are different windows from (21). Read 25 bits from each end and require two marks in each reading. The counts for both readings must use the same input integer. For each window measure the two marginal and joint frequencies conditional on its eligible starts, and separately among high starts with the same eligible probabilities. Also compute the joint count when reading only 17 bits at each end, still requiring two marks. A second control reads 25 bits but removes the anchor's single vote at each node it visits in both readings. A node that becomes empty does not qualify. All other starts, including merged partners, still count.

2. At m=32,36,40 both windows have joint frequency above 1% among eligible rows and above 1% among high rows.
3. At m=40 each 17-bit joint count is less than one twentieth of its own 25-bit count.
4. In the first window, the fraction of the original joint count left in the leave-one-out count is below 60% at 32 and above 60% at 40. Compare counts, since removing an even vote can create new marks. These are ratios of sizes.
5. At m=40 the last window has a larger joint frequency than the first window, using eligible denominators. In at least one of the two windows the joint frequency differs from the product of its marginals by at least 5% of that product.

Record zero denominators as inconclusive. Score each composite prediction as a whole. Publish all five outcomes and any incomplete runs. Do not adjust thresholds or stop based on outcomes. Use integer comparisons for all decisions. Check direct forward histories on smaller shells and compare overlaps with earlier published counts. Additional analysis, theorems and diagnostics are exploratory.
