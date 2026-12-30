# Reproducing repeated parity imbalances

[Paper](../output/pdf/parity-splits.pdf) · [Preregistration at d954dee](https://github.com/johnjanik/ATG_Collatz/blob/d954deefceba621c726cc469586edd52072a9b18/note/parity-splits-preregistration.md) · [Previous Equation (21)](../output/pdf/exceptional.pdf#page=19)

## How to repeat the study

Run from the repository root. The scan uses a little-endian machine, GNU C++17 with OpenMP and unsigned 128-bit integers, Python 3.10 or newer and the repository's Python dependencies. Plotting uses ReportLab and the paper uses pdfLaTeX. Allow about 3 GiB of free memory and 1.1 GiB of temporary disk space. The scan uses up to two workers. Set `OMP_NUM_THREADS=1` for a single worker.

- `make check-parity-splits` checks constants with rational enclosures, enumerates all inputs at 17 by a second method, verifies all 72 original block tables, compares 22,016 earlier cells and checks the pair counts, scores and five predictions.
- `make reproduce-parity-splits` repeats all nine complete shells, compares the binary stream of each with [its recorded digest](../data/parity_splits_streams.sha256), rebuilds the eight CSVs and runs the checks. This is the expensive step. The working files are released after each shell.
- `python3 src/parity_splits.py --reuse` rebuilds the summary and evaluates the preregistered comparisons from the saved counts. `python3 src/parity_split_scores.py` recomputes the signed scores.
- `make parity-splits` builds the figures and paper from the tables.

[The scanner](../src/parity_split_scan.cpp) enumerates starting integers by lifting their low bits. It uses the integer thresholds supplied by [the Python driver](../src/parity_splits.py). [The second pass](../src/parity_split_count.cpp) builds the two trees and the adaptive order. The uncompressed stream uses little-endian 64-bit words. Its header contains `m,N,B,sumY,sumZ,windows`. For each of the eight ordinary blocks it stores pairs of eligible and high counts in increasing word order. If `windows` is one, the two 26-bit arrays follow, one entry per word, with eligible in the low 32 bits and high in the upper 32 bits. Only the summaries and digests of these large arrays are stored in git. The scanner checks the 32-bit population limit.

## Count conventions

Each start in $S$ retains one vote, including after mergers. $N=|S|$ and $B=B_m$ are shell counts. The window population is fixed at its left edge by the possibility of reaching the continuation weight threshold with all remaining bits odd. All marks use this population. A `high` column counts members of the high subset after the test. Its frequency denominator is $B$. Other within-window frequencies use `eligible`.

Original blocks `0` through `7` have left and right cuts $\lfloor mj/4\rfloor$ and $\lfloor m(j+1)/4\rfloor$ in the $2m$ continuation bits, starting at zero. Blocks `8` and `9` are separate experiments on the first and last 26 bits for $m=32,34,36,38,40$. For length $l$, read $r=\lceil24l/25\rceil$ positions per order and require $k_l=\lceil l/25\rceil$ marks. A parent with $u$ even and $v$ odd votes is marked if $12v>13u$. A start can pass on either child.

## Tables

| Table | Rows | Interpretation |
|---|---:|---|
| [Shells](../data/parity_splits_shells.csv) | 9 | Even $m=26,\ldots,42$. `sumY` and `sumZ` are sums over $S$ of the iterates at $2m$ and $4m$ modulo $2^{64}$ for verification. Eligibility and high membership use exact trajectories. |
| [Words](../data/parity_splits_words.csv) | 39,168 | All original words, including empty cells. The least significant bit is the earliest position. `n` counts eligible starts matching that word, `high` the high subset. |
| [Levels](../data/parity_splits_levels.csv) | 1,724 | `reverse` is 0 for forward and 1 for reverse. `level` is the query number $d+1$. `nodes` counts occupied parents, `positive` marked parents, `above` visits to marked parents, `odd_above` odd votes there, `loo` visits marked after removing the anchor vote. `singleton` and `peak` give the number of size-one parents and largest parent size. `parent_sq` sums $(u+v)^2$ and `detail` sums $(v-u)^2$. |
| [Joint histograms](../data/parity_splits_joint.csv) | 2,730 | `forward,reverse` are the numbers of marks on the same start. `mode` 0 uses all $r$ queries, 1 uses the first $\min(17,r)$, 2 removes only this start's own vote at each of $r$ visits. Empty cells are omitted. |
| [Common starts](../data/parity_splits_common.csv) | 82 | `shared` and `shared_high` count starts passing both directions in both modes 0 and 2. Neither passing set has to contain the other. |
| [Adaptive histograms](../data/parity_splits_adaptive.csv) | 669 | `greedy` counts marks when reading the remaining bit with the smallest odd count, breaking ties by earliest index. `both` flags a pass in both ordinary readings. Each uses $12(v-e)>13u$ for `erase` $e=0,1,8$ locally on the original parent. No deletion changes any subsequent group. |
| [Window summary](../data/parity_splits_summary.csv) | 82 | Raw counts for `full`, `early` and `loo` in the three modes. `cut0`, `cut1` and `cut8` refer to local odd-vote discounts. `three` requires the adaptive and both ordinary readings on the same row. `cut0_both` is reported as `full_both`. |
| [Signed scores](../data/parity_splits_scores.csv) | 72 | Original blocks only. The five columns give integer numerators for the individual orders and their two- and three-way minima. Divide by `denominator` $=N^2$ and sum over blocks for shell totals. `_high` uses only high anchors with the same denominator. Divide `_peak` by $N$ for the maximum score in a block. |

## Recovering the main comparisons

For $Q_m$, sum `full_both` over blocks 0 through 7 and divide once by $N$. For each longer window compare `full_both` divided by `eligible` with the product of the two marginal frequencies on that window. To reproduce the fourth forecast use `loo_both / full_both`. The ratio `shared / full_both` answers a different question about retention of individuals.

For the signed pair estimates divide `detail` by `eligible`. In each original block take the smaller of the two directional maxima, then the largest over blocks, for $A_m$. For $A_m^{\rm half}$ use the left half of length $\lfloor l/2\rfloor$ in forward order and the remaining half in reverse. Take the largest value over both orders and all blocks up to query $\lceil24h/25\rceil$ for the corresponding half length $h$. The parent counts are unchanged. [The checks](../src/check_parity_splits.py) print both results.

Predictions 1–3 passed and 4–5 failed. The adaptive tests, scores and pair estimates were exploratory. The first setup run at 42 was stopped to extend a lookup table to index 33. The corrected scan completed all planned shells. The earlier tables also contained counts at 30, beyond the overlaps listed in the preregistration. Those counts are included in the cross-check.
