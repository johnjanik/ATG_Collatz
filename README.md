# Arithmetic tensor geometry and Collatz

[Read the research note (PDF)](output/pdf/atg-collatz.pdf) · [LaTeX source](note/atg-collatz.tex) · [Finite results](data/)

**Research status.** This project proposes a test of arithmetic tensor geometry (ATG) on two successive Collatz parity blocks. It gives elementary reductions, a failed tensor construction with a rank obstruction, and reproducible counts. The key tensor upper bound, the exclusion of divergent trajectories, and the exclusion of nontrivial positive cycles are open.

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

Run from the repository root on a Unix-like system. The standard checks use Python 3.10 or later with no third-party packages. Regeneration uses GNU Make and a C++17 compiler supporting unsigned 128-bit integers, such as GCC. Rebuilding the PDF uses ReportLab and pdfLaTeX with the packages listed at the top of the source.

| Command | Result |
| --- | --- |
| `make check` | Check the character, coding, shift inequality, rational cycle bounds, binomial minors and saved counts. |
| `make reproduce` | Rebuild both counters, generate fresh CSV files under `build/`, compare with the saved tables, and run the checks. |
| `make note` | Render the vector figure and compile the ten-page PDF. |

* [Window counts](data/window_counts.csv) cover $8\le m\le34$. The first two counts are the numbers of starts staying at or above their initial value through $m$ and $2m$ shortcut steps. The last two restrict to the minimum admissible first weight $k_{\min}=\lceil m/\alpha\rceil$. The code enumerates first words by lifting one input bit at a time. A separate direct scan checks all counts through $m=18$.
* [Upper-bit counts](data/address_counts.csv) cover $8\le m\le22$. For each $u$, $h_u$ counts the length-$2m$ words with those upper bits and $3^{k_j}\ge2^j$ at every prefix. The columns give the total across $u$, the count at 1, extrema, an upper-bit value attaining the maximum, the mean, the maximum divided by the mean, and the 32nd root of the mean of $(h_u/\bar h)^{32}$. The last three columns are rounded.
* [The all-address counter](src/address_moments.cpp) correlates the multiset of first endpoints with the set of permitted second residues for each first weight. It uses exact cyclic convolutions modulo 998244353. Each output count is at most $2^m$, smaller than the modulus. Dynamic programming verifies the totals. Direct enumeration verifies all upper-bit choices through $m=10$ and four choices thereafter.

At $m=34$, the observed two-block count is 21,205,363 against a mean of 21,202,093.81. The mean here is a combinatorial identity. The closeness of one prescribed value to it is finite evidence only.
