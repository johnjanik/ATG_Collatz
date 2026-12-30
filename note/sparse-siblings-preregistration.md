# Signed differences inside sparse surviving prefixes

Base revision 7434ac0, following Corollary 11 of *Repeated parity imbalances*. The earlier study provides the total shell sizes, original word occupancies and unpartitioned level counts. They are checks, not new evidence. This plan precedes the new prefix breakdown.

## Hypothesis

For the early levels used by Corollary 11, typical squared odd-minus-even differences inside a prefix should be of the order of its parent occupancy. I expect this to remain true in the sparse population with the original starting multiplicities. I also expect little average alignment of the signs across distinct sparse prefixes. A few late positions may exhibit excess variance from merging. The asymptotic conjecture is exponential decay of the high fraction. The following finite comparisons do not decide it.

## Sample and measurements

Enumerate all eligible starts on shells m = 24, 28, 32, 36, 38. Continue through 1. Group by the first t = floor(3m/4) actual parity bits, equivalently the input residue modulo 2^t. A group w is sparse if its size in S is less than 2^(m-t) times 2^(-0.00000001m), which on these shells just excludes complete progressions. Classify before applying any window restriction. Use all eight original blocks and their original eligible sets. In each order read the outer half, taking the shorter half on the left for odd lengths, through ceil(24h/25) levels for half length h. Never coalesce votes at equal quotients.

At each level and parent c in a specified order and block, write z_wc for the number of window-eligible sparse starts from w and D_wc for its odd minus even votes. Pool levels, orders and blocks using counts. Put

- V = sum z_wc
- L = sum D_wc^2
- G = sum over parents of (sum over w of D_wc)^2, using the same sparse starts
- H = sum D_wc^2 / z_wc over nonempty cells
- P = number of nonempty cells

The ratios L/V and H/P would have mean one for independent fair votes conditional on parent membership. The signed cross term is G - L. A separate comparison takes only the visited cells with z_wc at least 16. A strong positive visit means 12v > 13u for local child counts u,v. The direction and the gate are fixed before comparing. We count visits to marked parents on either child.

## Finite predictions

1. The sparse share of S exceeds 95% at 32, 36 and 38.
2. L/V and H/P are both between 0.90 and 1.10 at 32, 36 and 38.
3. At 36 and 38 the last block has a larger L/V than the first, with at least a 1% relative excess at one of these two sizes.
4. The absolute signed cross term |G - L| is less than 20% of L at both 36 and 38, pooled across all blocks, levels and orders.
5. At 36 and 38 at least 15% of sparse visits pass the local 52% test. At each size the rate among visits with z_wc at least 16 is smaller than the unrestricted local rate.

Score each composite as a whole. A zero denominator is inconclusive. Use exact integer comparisons or rational arithmetic. Publish misses, checks and changes. All decompositions beyond these comparisons are exploratory.
