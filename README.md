# Arithmetic tensor geometry and Collatz

[Read the research note (PDF)](output/pdf/atg-collatz.pdf) · [LaTeX source](note/atg-collatz.tex) · [Finite results](data/)

[Read the follow-up on shift overlap (PDF)](output/pdf/shift-overlap.pdf) · [LaTeX source](note/shift-overlap.tex)

**Research status.** The proposed uniform ATG bound on two successive Collatz blocks remains open. The follow-up proves the strict bound through $m=364$, gives a lower bound valid for every integral lift modulo two, and identifies the missing cancellation estimate. The exclusion of divergent trajectories and the exclusion of nontrivial positive cycles remain separate open problems.

## The tensor question in Sections 6–7

After merging repeated endpoints, let $X$ be the set of first-block endpoints modulo $2^m$ at weight $k$ and $Y$ the set of permitted continuations. Each upper-bit choice $u$ acts by a shift $s=3^k u$. The matrix of that shift has rank $r_s=|X\cap(Y-s)|$. The tensor combines 48 independent rows at the **same shift**. The rank-moment test

$$
\sum_s r_s^{32}\le 2^{30m+o(m)}
$$

would imply the proposed cost bound $45m+o(m)$. Each rank counts distinct matching endpoints for one weight. The original note's moment of $h_u$ counts starts with multiplicity across all weights.

* **What the ranks miss.** Sections 2–4 of the follow-up bound the cost using overlaps among the row and column sets. Corollary 4 gives a condition under which the rank-moment test is sharp up to $o(m)$, even for integral lifts. Sections 5–6 give two families of general shift tensors with identical ranks at every shift and costs on opposite sides of $45m$. These are comparison examples, and neither is asserted to arise from Collatz.
* **The remaining estimate.** Equation (8) expresses the effect of revealing a shift bit as a signed sum of continuation counts. The moment test is equivalent to bounding the largest normalized $L^{32}$ norm of these differences by $2^{29m/32+o(m)}$. Proposition 7 proves the estimate through $j\le0.0214m$. Equations (11)–(12) give a cumulative test that allows exceptional levels.
* **What the construction achieves.** Theorem 9 splits a tensor power according to the product of its ranks. For the high ranks one site can test membership after receiving both a row and a shift. This gives $\mathcal P\le48\log_2|X|+\tfrac{96}{95}\log_2|Y|$. At critical weight the whole set of shifts still needs the moment estimate to reach the asymptotic target within this family of bounds. Applying the construction separately to groups with smaller row or column unions is an open direction.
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

Run from the repository root on a Unix-like system. The standard checks use Python 3.10 or later with no third-party packages. Regeneration uses GNU Make and a C++17 compiler supporting unsigned 128-bit integers and population counts, such as GCC. Both PDFs use pdfLaTeX. The first note also uses ReportLab for its figure.

| Command | Result |
| --- | --- |
| `make check` | Check the original reductions, the signed identity at $m=10$, the weight table, the overlap certificate, and the numerical constants. |
| `make reproduce-overlap` | Rebuild the overlap and weight tables and a smaller profile through 22 of 30 bits. Compare both counters with direct enumeration on small inputs. |
| `make reproduce-profile` | Recompute the full rank profile including all 30 bits. The two large arrays alone occupy 4 GiB. |
| `make reproduce` | Regenerate and compare all five tables, including the full profile, then run the checks. |
| `make followup` | Compile the follow-up PDF. |
| `make note` | Render the vector figure and compile both PDFs. |

### Follow-up data

* [Weight bounds](data/weight_bounds.csv) list every admissible pair through $m=365$. The `certified_by` column gives the first successful test, or `unresolved`. With $a=|A_k|$ and $b=|Y|$, `moment` tests $a^{32}b<2^{30m}$, `wire` tests $a^{48}<2^{44m}$, and `power` tests $a^{48\cdot95}b^{96}<2^{45\cdot95m}$. The [generator](src/weight_bounds.py) counts suffixes backward and uses integer powers. The [checker](src/check_overlap.py) counts them forward and verifies the inequalities with rational bounds on logarithms.
* [Rank profiles](data/rank_profile.csv) give the minimum, maximum, value at $u=1$, and exact sum of 32nd powers of the pair counts $c_j(z)$ in Section 7. Multiply each count by $2^{j-m}$ to get its conditional mean rank. [The counter](src/rank_prefix.cpp) uses cyclic convolution with a check on the modulus and direct counts at three addresses for full profiles. At $m=30$ the last parity bit is free. A length-$2^{29}$ transform modulo 3221225473 recovers both equal children. The first 22 levels are independently recovered modulo 998244353. [Python](src/rank_profile.py) evaluates all powers with unbounded integers.
* [Overlap histograms](data/overlap_19_12.csv) record the [counter's](src/overlap_counts.cpp) parameters followed by coset frequencies and ordered intersection counts by source rank. Rows marked `column_bound` use a certified upper bound from the autocorrelation of $X$. All other intersection sizes are exact. The checker evaluates equations (3)–(5) by rational arithmetic.

### Original data

* [Window counts](data/window_counts.csv) cover $8\le m\le34$. The first two counts are the numbers of starts staying at or above their initial value through $m$ and $2m$ shortcut steps. The last two restrict to the minimum admissible first weight $k_{\min}=\lceil m/\alpha\rceil$. The code enumerates first words by lifting one input bit at a time. A separate direct scan checks all counts through $m=18$.
* [Upper-bit counts](data/address_counts.csv) cover $8\le m\le22$. For each $u$, $h_u$ counts the length-$2m$ words with those upper bits and $3^{k_j}\ge2^j$ at every prefix. The columns give the total across $u$, the count at 1, extrema, an upper-bit value attaining the maximum, the mean, the maximum divided by the mean, and the 32nd root of the mean of $(h_u/\bar h)^{32}$. The last three columns are rounded.
* [The all-address counter](src/address_moments.cpp) correlates the multiset of first endpoints with the set of permitted second residues for each first weight. It uses exact cyclic convolutions modulo 998244353. Each output count is at most $2^m$, smaller than the modulus. Dynamic programming verifies the totals. Direct enumeration verifies all upper-bit choices through $m=10$ and four choices thereafter.

At $m=34$, the observed two-block count is 21,205,363 against a mean of 21,202,093.81. The mean here is a combinatorial identity. The closeness of one prescribed value to it is finite evidence only.
