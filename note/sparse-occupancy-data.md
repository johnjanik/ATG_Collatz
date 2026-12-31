# Sparse Collatz populations — data and verification

[Paper](../output/pdf/sparse-occupancy.pdf) · [Plan published before the census](https://github.com/johnjanik/ATG_Collatz/blob/396a97c0f2949244f065134198b4b8cb0cd736ba/note/sparse-occupancy-preregistration.md) · [Saved tables](../data/sparse-occupancy)

## Reproduction

Run from the repository root with Python 3.10 or newer, assertions enabled, GNU Make and a C++17 compiler with unsigned 128-bit integers. The audit uses `g++`. The census and checks use the Python standard library. Building the paper also requires ReportLab with its bundled Vera fonts and a TeX installation with pdfLaTeX and the packages listed in [the source](sparse-occupancy.tex).

| Command | What it does |
|---|---|
| `make check-sparse-occupancy` | Check the saved tables, cross-check earlier totals where available, recompute the six decisions and verify the numerical margins using rational bounds on logarithms. |
| `make reproduce-sparse-occupancy` | Rebuild the scanner if needed, rerun the complete census, generate tables under `build/sparse-occupancy/`, compare all three files byte for byte with the published data, check the margins and run the independent audit. Allow several minutes. |
| `make compare-sparse-occupancy` | Compare the tables from an existing run to the published CSV files. |
| `make audit-sparse-occupancy` | Run the independent audit. Generate the intermediate census files first if missing or stale. |
| `make sparse-occupancy` | Draw the figures and typeset [the paper](../output/pdf/sparse-occupancy.pdf) from the saved data. |

The [driver](../src/sparse_occupancy.py) supplies exact cutoffs to the [scanner](../src/sparse_occupancy.cpp). The [audit](../src/audit_sparse_occupancy.py) enumerates starting residues independently, recomputes each trajectory and tries every admissible progression, including intervals with empty endpoints, at $m=16,20,24$. It checks both endpoint sums and every pair statistic as integers. At 36 it compiles a temporary copy of [the previous recursion](../src/four_block.cpp) with its range adjusted to confirm $N,B_m$ independently. Only $24,28,32,36$ enter the predictions. The [numerical checks](../src/check_sparse_occupancy.py) verify the constants used in the proofs. They do not verify the Subspace Theorem or establish a finite onset for the asymptotic results.

## Population table

[populations.csv](../data/sparse-occupancy/populations.csv) has one row per complete dyadic shell. Take $n=2m$, $t=3m/4$ and $L=2^{m-t}$. Each $2^m\le x<2^{m+1}$ has one vote. From $X_0=x$ divide even inputs by two and take $(3X_j+1)/2$ on odd inputs, continuing through 1. Write $W_j$ for the number of odd inputs before time $j$ and $s_j=(\log_2 3)W_j-j$.

| Column | Meaning |
|---|---|
| `m` | Shell exponent. |
| `prefixes` | Length-$t$ parity words surviving $s_j\ge0$ through $t$, including prefixes with no eligible lifts later. |
| `N` | Size of $S$, the starts surviving through $n$ with $5W_n<7m$. |
| `k`, `B` | $k=\lceil(2/\log_2 3-0.7)n\rceil$ and the number in $S$ with $W_{2n}-W_n\ge k$. These are the high starts. |
| `sparse`, `sparse_high` | Number in $\mathcal A_{0.011}$ and number there that are high. |
| `sparse_band`, `sparse_band_high` | Same counts after requiring $\min_{j\le 2n}s_j\ge-0.74m$ and $s_{2n}\ge-0.218949m$. |
| `sumY`, `sumZ` | Sums of $X_n$ and $X_{2n}$ over all of $S$, counting repeated endpoints with their original multiplicities. |
| `bin_num`, `bin_den` | Exact numerator $\sum_{i=k}^n\binom{n}{i}$ and denominator $2^n$ of the fair binomial reference. |

For each parity prefix $w$ write $x=x_w+2^t v$ with $0\le x_w<2^t$ and $L\le v<2L$. Let $S_w$ be its eligible starts and $N_w=|S_w|$. A start is sparse if every progression containing its index with step $2^e3^b$ for nonnegative integers $e,b$ and $V\ge2^{0.075m}$ consecutive terms in this interval has fewer than $V^{0.989}$ eligible starts. The scanner tests this using $V^{40}\ge2^{3m}$ and integer powers of the count and $V$. All densities and all $N_w$ use the full $S$ before further tests.

## Pair table

[pairs.csv](../data/sparse-occupancy/pairs.csv) counts unordered pairs of distinct sparse starts in the height band at each `m`. Both starts share $w$, $W_n$ and the cumulative weights at the ends of the four consecutive continuation segments of length $\ell=n/4$. This fixes both high classifications to be the same. Equal terminal integers are allowed.

| Column | Meaning |
|---|---|
| `part` | `all` includes both high and low pairs. `high` keeps only high pairs. |
| `cut` | `all` uses all compatible pairs. `gap` requires $g=|v-v'|>N_w^{1.01}$. `unit` requires $u>N_w^{1.01}$ after stripping every factor of two and three from $g$. These three populations are nested. |
| `pairs`, `hits` | Number of pairs after the cut and number agreeing on the first parity of all four segments. |
| `weight_num`, `weight_den` | Sum over pairs of $\prod_{j=1}^4(r_j^2+(\ell-r_j)^2)$ with common segment weights $r_j$, and common denominator $\ell^8$. Their ratio is an expected number of hits. |
| `expected_weight`, `expected_fair` | Decimal versions of the segment-weight expectation and `pairs` divided by 16. |

For example, the high `unit` row at $m=36$ has 224 hits from 2,874 pairs. Its fixed-weight reference is $2389473428240/11019960576$, about 216.83. Fixing weights uses future information. This is a retrospective comparison. Pairs can share starts, so the counts do not describe independent trials.

## Forecasts and limits

[forecasts.csv](../data/sparse-occupancy/forecasts.csv) uses `id` from the numbered [preregistration](sparse-occupancy-preregistration.md) and `result` equal to `pass`, `fail` or `inconclusive`. The code uses integer cross-products and the stated strict or inclusive endpoints. All six forecasts passed. The experiment tests four separated bits. The long-window statistic $\overline R$ on [pages 15–16](../output/pdf/sparse-occupancy.pdf#page=15) requires much larger lengths. No estimate of its limiting growth rate is inferred from these tables.
