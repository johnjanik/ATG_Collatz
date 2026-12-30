# Signed differences in sparse prefixes

[Paper](../output/pdf/sparse-siblings.pdf) · [Preregistration](sparse-siblings-preregistration.md) · [Scanner](../src/sparse_siblings.cpp) · [Aggregation](../src/sparse_siblings.py) · [Gap tests](../src/sparse_gap_tests.py) · [Checks](../src/check_sparse_siblings.py)

## Reproduce the results

Run from the repository root with GNU Make, a C++17 compiler supporting OpenMP and unsigned 128-bit integers, and Python 3.10 or newer with the repository's scientific Python dependencies. Building the note also uses ReportLab and pdfLaTeX.

```sh
make check-sparse-siblings
make reproduce-sparse-siblings
make sparse-siblings
```

The first command verifies the checked-in tables, runs independent literal orbits for the complete shells at 16 and 19, and checks the analytic margins. The second repeats the entire scan for 24, 28, 32, 36 and 38 with at most two workers, rewrites the tables and runs the checks. The last builds the vector plots and the paper. To recompute only the summaries and matching from the existing counts, run `python3 src/sparse_siblings.py --reuse` and `python3 src/sparse_gap_tests.py`.

The registered comparisons use the original half readings. The alternative groups, floors, gap matching and fair-vote comparison are exploratory. The scanner is specialized to $16\le m\le38$. On this range the sparse cutoff excludes precisely full progressions, and every piece used by the scanner has $\lceil24h/25\rceil=h$. Extending to larger shells would require revisiting these facts, the storage bounds and the arithmetic widths.

## Units and keys

Each start in $[2^m,2^{m+1})$ contributes separately, even if two paths later reach the same integer. We use the shortcut Collatz map and continue through 1. See pp. 2–3 of the paper for $S$, the high event, sparse set $U$ and eligibility $V_j$. A prefix fixes the first $t=\lfloor3m/4\rfloor$ parities. Write $n=x_w+2^t v$ with $0\le x_w<2^t$ and $L=2^{m-t}\le v<2L$. In the CSV files the column `L` denotes the **sum of squared sibling differences**, while $L$ in the lift formula is the length of the progression.

* `block` runs from 0 through 7. The cuts after time $2m$ are $\lfloor jm/4\rfloor$. Eligibility is frozen at the original block entrance, including for reverse readings and quarters.
* `reverse=0` reads the first half forwards. `reverse=1` reads the last half backwards. The first half is shorter for odd lengths. `d` is the number of answers before the current query. The earliest chronological bit of `word` and `c` has place value 1, including when reading from the right.
* A nonempty cell has $o$ odd votes, $e$ even votes, $z=o+e$ and $D=o-e$. The common totals `votes`, `odd`, `cells`, `L`, `positive`, `pairs` and `positive2` count $\sum z$, $\sum o$, occupied cells, $\sum D^2$, $\sum D_+$, $\sum z^2$ and $\sum (D_+)^2$ respectively. Pair counts are ordered and include self-pairs.
* All entries are integers. Use arbitrary precision for `H_num` and `H_den`. Only the two endpoint checksums wrap modulo $2^{64}$. The phase uses an exact power-of-two residue.

## Original readings

| Table | Interpretation |
|---|---|
| [shells](../data/sparse_siblings_shells.csv) | One row per shell with $t$, `N` in $S$, `B` high, and `sumY` and `sumZ` over $S$ at times $2m$ and $4m$. |
| [prefixes](../data/sparse_siblings_prefixes.csv) | Among words surviving to time $t$, `prefixes` counts words by weight and final `size` in $S$, including size zero. `high` counts high starts in those words. |
| [words](../data/sparse_siblings_words.csv) | For each whole block word, `n` counts eligible starts and `high` the high subset. `sparse` and `sparse_high` impose $U$ as well. |
| [parents](../data/sparse_siblings_parents.csv) | For each block, direction, depth and answer string `c`, compute local statistics within each sparse prefix before summing over prefixes. `marked` counts visits to cells with $12o>13e$, `large` visits with $z\ge16$, `large_marked` visits with both. `peak` is the largest local $z$. |
| [sizes](../data/sparse_siblings_sizes.csv) | Same local cells, pooled by $z$. Here `marked` and `strong` count **cells**, at odd shares strictly above 0.52 and 0.52001 respectively. Multiply by $z$ to count visits. |
| [blocks](../data/sparse_siblings_blocks.csv) | Pool both readings and all levels in each block. `G` sums $(\sum_w D_{wc})^2$ over parents, `cross` is `G` minus `L`. |
| [summary](../data/sparse_siblings_summary.csv) | Shell totals. `sparse` and `sparse_high` count starts once each. `H_num` divided by `H_den` is $\sum D^2/z$ over occupied cells. Divide again by `cells` for the second registered variance comparison. |

## Alternative groupings and signed gaps

| Table | Interpretation |
|---|---|
| [folded](../data/sparse_siblings_folded.csv) | On $U\cap V_j$, retain the first $t-d$ prefix bits and all $d$ answers. Use the full $t$ bits to decide sparsity first. |
| [floor](../data/sparse_siblings_floor.csv) | `good` counts $\mathcal G$ from (12), imposing $U$, minimum height at least $-0.74m$ through time $4m$ and final height at least $-0.49m$. `good_high` counts its high starts. |
| [quarters](../data/sparse_siblings_quarters.csv) | On $\mathcal G\cap V_j$ partition the forward parent by the full prefix and exact entrance weight $W_b$. Quarter $q=0,1,2,3$ starts at $\lfloor q\ell/4\rfloor$ inside a block of length $\ell$. |
| [gaps](../data/sparse_siblings_gaps.csv) | At the final query of the very first (`end=0`) and last (`end=1`) quarters, further split by the eight phase intervals of (17). `weight` is $W_b$. For `g` equal to $\lvert v'-v\rvert$, `count` counts ordered pairs and `same` counts actual next-bit agreements. `scaled` sums $L\,2^{-\lceil\log_2 z_A\rceil}$ per pair in refined cell $A$. |
| [matching](../data/sparse_siblings_matching.csv) | One row per shell, probe and entrance weight. `shift` is the first positive shift within $1/16$ of the antipode. `gaps` counts distinct strictly positive absolute gaps, `pairs` counts all ordered pairs, `rows` counts diagonal pairs. The remaining columns use the scaled units below. |

Each nonzero absolute gap in the raw table represents both orientations. The matching code gives half its weight to each orientation. Divide by $LN$ to recover the normalization of (19). `total`, `diagonal` and `signed` give all weight, self-pair weight and signed weight including the diagonal. `matched` and `matched_off` give the overlap with the translate in (25), before and after deleting the diagonal. `nearby` and `free` give twice the largest mass matched to the opposite sign after deleting the diagonal, respectively at radius $2^{\lfloor m/8\rfloor}$ and unlimited radius.

For the green points on p. 19, sum `nearby` over entrance weights, then divide by the sum of `total - diagonal`. The orange points use `matched_off` with the same denominator. The signed percentage uses `signed - diagonal`. All matches are made inside one entrance weight before pooling. These measurements use $J=4$ and omit only the diagonal. They do not evaluate the asymptotic removals in (27) or the $J=32$ partition.
