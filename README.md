# Arithmetic tensor geometry and Collatz

[Endpoint collisions and repeated residuals (PDF)](output/pdf/endpoint-collisions.pdf) · [LaTeX source](note/endpoint-collisions.tex) · [Finite results](data/)

[The lifted Collatz path and later shift bits (PDF)](output/pdf/lifted-cancellation.pdf) · [LaTeX source](note/lifted-cancellation.tex)

[Winding geometry and cancellation (PDF)](output/pdf/cancellation.pdf) · [LaTeX source](note/cancellation.tex)

[Shift overlap in the Collatz tensor (PDF)](output/pdf/shift-overlap.pdf) · [LaTeX source](note/shift-overlap.tex)

[Original research note (PDF)](output/pdf/atg-collatz.pdf) · [LaTeX source](note/atg-collatz.tex)

**Research status.** The uniform $45m+o(m)$ cost bound on two successive Collatz blocks remains open. The strict bound is now proved for every admissible pair through $m=419$. The latest note controls repeated positive residuals on the same shift and reduces a sufficient asymptotic estimate to a ninth moment of first-block endpoint counts. Excluding divergent trajectories and excluding nontrivial positive cycles remain separate open problems.

## Does the trefoil determine the site geometry?

The ATG price of a shared binary wire measures the distance between its sites. Four equally spaced points on the trefoil with intrinsic arclength violate the squared quadrilateral inequality for these distances. A shortest closed geodesic gives the same obstruction on a flat torus. The trefoil embedded in Euclidean space with chord distances remains a possible placement.

At fixed times $i$, an exact winding coordinate $ai-bk_i$ with $b\ne0$ determines the cumulative odd count $k_i$ and conversely. Relabeling it cannot distinguish the trefoil slope from other slopes. Sections 1–2 of [Winding geometry and cancellation](output/pdf/cancellation.pdf) give a test for a stronger geometric claim. Hold the output tensor and sites fixed, change the auxiliary geometry, and compare the resulting bounds including the cost of transporting labels.

## The tensor question in Sections 6–7

After merging repeated endpoints, let $X$ be the set of first-block endpoints modulo $2^m$ at weight $k$ and $Y$ the set of permitted continuations. Each upper-bit choice $u$ acts by a shift $s=3^k u$. The matrix of that shift has rank $r_s=|X\cap(Y-s)|$. The tensor combines 48 independent rows at the **same shift**. The rank-moment test

$$
\sum_s r_s^{32}\le 2^{30m+o(m)}
$$

would imply the proposed cost bound $45m+o(m)$. Each rank counts distinct matching endpoints for one weight. The original note's moment of $h_u$ counts starts with multiplicity across all weights.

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

Section 5 proves that the one-block exponent $d$ is sharp. Sections 6–7 ask whether the tensor joining 48 choices of first and second blocks with the **same** upper bits admits an ATG cost at most $45m+o(m)$ in the near-critical weight range. This would reduce the two-block exponent to at most $0.946$. The simplest binomial lift preserves parity and fails the cost test. Section 9 explains the stronger, address-specific estimate needed for an actual divergence exclusion.

## Reproduce the calculations

Run from the repository root on a Unix-like system. The standard checks use Python 3.10 or later with no third-party packages. Regeneration uses GNU Make and a C++17 compiler supporting unsigned 128-bit integers and population counts, such as GCC. All five PDFs use pdfLaTeX. The vector figures use ReportLab.

| Command | Result |
| --- | --- |
| `make check` | Check the reductions, small endpoint counts, all 59 signed levels, the 356 pairs of resolutions, the weight table, the overlap certificates, the endpoint bounds given the archived peaks, and the numerical constants. |
| `make reproduce-overlap` | Rebuild the overlap and weight tables and a smaller profile through 22 of 30 bits. Compare both counters with direct enumeration on small inputs. |
| `make reproduce-profile` | Recompute the full rank and signed profiles including all 30 bits. The two large arrays alone occupy 4 GiB. |
| `make reproduce-intersections` | Recompute all large intersections at $(19,12)$ and compare both new counters to direct enumeration on six small instances. |
| `make reproduce-lift` | Regenerate the dyadic and ternary profiles and compare every rank vector with direct counts on seven small instances. |
| `make reproduce-endpoints` | Recompute the three endpoint tables and check both counters against direct enumeration on seven small instances. Allow about 3 GiB of working memory. |
| `make reproduce` | Regenerate and compare all eleven tables, including the full profiles, then run the checks. |
| `make endpoints` | Plot the price bounds and compile the endpoint PDF. |
| `make lift` | Render the two panels of signed norms and compile the lifted path PDF. |
| `make cancellation` | Render the signed profile figure and compile the winding geometry PDF. |
| `make followup` | Compile the follow-up PDF. |
| `make note` | Render the four vector figures and compile all five PDFs. |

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
