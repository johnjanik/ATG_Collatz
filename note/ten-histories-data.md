# Data for Ten fixed Collatz histories

[Paper](../output/pdf/ten-histories.pdf) · [Source](ten-histories.tex) · [Preregistration at baeea2f](https://github.com/johnjanik/ATG_Collatz/blob/baeea2f4e4762d7e2567c3efa6d43c9619688e82/note/ten-histories-preregistration.md) · [Preceding Theorem 4](../output/pdf/companion-switching.pdf#page=12)

## Scope

The registered census covers the two specified prefix classes at each of $m=76,80,84$ and one prescribed sequence of answers. All five forecasts on [page 5](../output/pdf/ten-histories.pdf#page=5) held. The $m=96$ extension, the controls requiring half the partners to change, and the per-anchor list counts are exploratory. All runs are deterministic enumerations. The forecasts have no sampling error estimates or significance levels.

Each prefix specifies a residue $x_w$ modulo $2^t$, where $t=3m/4$. For every $L\le v<2L$, $L=2^{m-t}$, form $x=x_w+2^tv$ and test the exact survival and weight conditions on page 4. Follow the shortcut map through 1. The retained starts are the voters, even when they coalesce. For a query $j$ require odd answers and phase bin 3 at every earlier query in the window. Compute weights using all current voters in this state, without the high cutoff. The same ordered pair of different partners must work for every anchor in an intersection. Each partner must share the prefix and follow the odd, bin 3 path through its own query.

The local test enlarges one window to three consecutive queries. At these lengths the original construction has only one query per nonempty window. The experiment uses two prefixes, a single $W_n$, and positive support on at least one prefix. It omits the original support threshold, activity and majority gates, marks and graph deletion. The observed odd shares would fail the majority test. The counts describe this local arithmetic calculation only. They provide no estimate for Equation (20) in the paper.

## Reproduce from the repository root

Keep Python and C++ assertions enabled. The checks use Python 3.10 or later with the standard library. Regeneration uses GNU Make, a C++17 compiler with 64-bit unsigned long, unsigned 128-bit arithmetic and GMP with C++ headers. The PDF uses pdfLaTeX, the packages listed in the source and Python ReportLab with the bundled Vera fonts.

| Command | Work |
|---|---|
| `make check-ten-histories` | Check the numerical inequalities, integer trajectories in the saved paths, aggregate identities, forecasts, exploratory results and matching ranks in the 17-anchor example. |
| `make audit-ten-histories` | Screen all 33,554,432 lifts at 96 and independently count the 2,176 published block entries. |
| `make reproduce-ten-histories` | Recompute every CSV under `build/ten-histories/`, compare byte for byte with the repository and run both checks above. Allow several minutes and about 1 GB of scratch space. |
| `make ten-histories` | Build the two vector figures and the paper. |
| `make check-companion-switching` | Check the archived [earlier census](../experiments/companion-switching/README.md) against the original shell sums. |

The code uses the stated lengths, fixed widths and block sizes. Enlarging the scan requires checking the bounds on all arrays and intermediate products.

## What the tables contain

The [main data directory](../data/) contains the three registered lengths together. The [extension directory](../data/ten96/) contains the $m=96$ files. The following names are shared unless indicated. All values used for the arithmetic and comparisons are integers. Use arbitrary precision when reading the large integers.

| File | Fields and interpretation |
|---|---|
| `ten_populations.csv` | One row per prefix. `r` is $W_n$, `k` the high cutoff, `xw` the least nonnegative prefix representative. Counts and exact sums are over all retained starts and their actual $Y=X_n,Z=X_{2n}$, $n=2m$. |
| `ten_states.csv` | Each query before refinement, including the odd vote count. `offdiag` is total scaled weight at all nonzero gaps. `positive,negative` are its two parts before cuts. `arcs` count candidate gaps, including zero mass. Each of `groups` uses 16 per sign. Unmatched counts include valuation exclusions. `cut,fail1,fail2,fail3,pass` partition matched positive gaps. |
| `ten_cells.csv` | Current prefix and bin cells. With $z$ voters, `pairs` is $z(z-1)$ and `scale` is $L2^{-\lceil\log_2 z\rceil}$ for $z>0$, zero otherwise. Each ordered pair contributes this integer at its absolute lift gap. |
| `ten_gap_weights.csv` | Number and scaled weight of all gaps $1$ through $L-1$ by outcome code, including gaps with zero weight. |
| `ten_paths.csv` | All possible first partners. These have the first two bits odd and the first two bins 3. `bits` is $b_0+2b_1+4b_2$. Anchors and possible second partners also have `bits=7,q2=3`. `a` is $W_{2n}-W_n$. The integers `x,Y,Z` are retained separately. |
| `ten_events.csv` | Registered lengths only. For each prefix, transition ending at `j` and first failure `color`, count eligible anchors and partners, ordered edges and the numbers incident to any such edge. |
| `ten_transitions.csv` | Registered lengths only. Counts of all distinct anchor–partner incidences by the two gap codes, before filtering for a change. |
| `ten_degrees.csv` | For each anchor, `degree1,degree2` count all successful partners at 1 and 2. `new` counts explicit earlier failures. `allnew` includes every earlier nonpass. `half` and `broad` require positive degrees and at least half new at each change under these respective definitions. |
| `ten_joint.csv` | Pairs of partners counted by failure type and anchor condition. Both transitions must have the same first failed comparison. See below. |
| `ten_half.csv`, `ten_broad.csv` | Recompute the same intersections allowing only anchors passing the corresponding degree control. The two witnessing edges still require explicit earlier failures. |

The codes run from 0 to 7 in the following order.

| Code | Meaning |
|---|---|
| 0 | Outside both arcs |
| 1 | Negative arc |
| 2 | Positive arc without a match |
| 3 | Matched positive gap below the required size or without observed weight |
| 4, 5, 6 | First failure of comparisons 1, 2, 3 respectively, as ordered on page 3 |
| 7 | All three comparisons pass |

In the joint tables, `all` allows all anchors, `high` requires $a\ge k$, and `fixed` requires this and one common $a$. The latter is equivalent here to a common $W_{2n}$ because $W_n$ is fixed. The terminal integers may differ. For each ordered pair and failure type take the largest permitted intersection, optimizing over $a$ in fixed mode. The fields `pairs` and `ten` count pairs attaining at least one and at least ten anchors, once per pair within each row. `maximum` is the largest intersection. The winning `y1,y2` are lift indices. Break ties by their lexicographic order and then the least common `weight` (use $-1$ when inapplicable). The first up to ten winning lifts are in `anchors`.

## Four extra tables at 96

* [Witness](../data/ten96/ten_witness.csv) gives all 17 prefix-1 lifts and exact starts and endpoints. Their gaps `g,h` use partners 22,843,468 and 25,215,463 respectively.
* [Tests](../data/ten96/ten_tests.csv) gives the 68 outcomes and individual weight `w`, cut positive sum `P` and uncut negative sum `N`. The plotted quantity is $(P-N)/(P+N)$.
* [Blocks](../data/ten96/ten_blocks.csv) gives each matched group by query and group number, with side 0 positive, side 1 negative, zero-based rank within each block and uncut scaled weight.
* [Coverage](../data/ten96/ten_coverage.csv) has one row per high anchor and failure type. `first,second` count that anchor's partners for the two changes. Their sets are disjoint because they impose opposite decisions at query 1. Thus `lists` is their exact product. `extend` counts the lists also working for at least nine other high anchors of the same weight. Zero lists give an undefined fraction. These counts use the unfiltered local test.

For the first comparison, 6,026 distinct ordered pairs reached ten in fixed mode. A pair with $a'$ common anchors of a qualifying weight contributes $a'$ incidences for that weight. This gives 62,825 covered incidences out of 410,695,901 over 386 high anchors. The denominator weights each anchor by its number of lists. If each anchor instead gets a single vote on whether any list extends, 187 of 386 vote yes.

## Independent checks

[The scan](../src/ten_histories.cpp) uses exact GMP jumps of up to 12 steps. Phase extraction only needs the low bits of a product modulo a power of two at most $2^{123}$. For the large first query [the autocorrelation](../src/ten_counts.h) uses a transform of length $2L$ modulo 2,013,265,921 with generator 31. Zero padding prevents aliasing. The sum of cell sizes times scales is checked below the prime, so every one-sided coefficient is recovered exactly before doubling. At 84 the direct pair loops and transform give identical full vectors of weights, gap codes and matched groups.

[Python intersections](../src/ten_intersections.py) and [packed C++ intersections](../src/ten_large.cpp) agree byte for byte at the three registered lengths. The C++ implementation also computes the extension and degree controls. [The per-anchor analysis](../src/ten_coverage.py) checks the count of winning fixed-weight pairs against that implementation. [The witness extractor](../src/ten_witness.py) saves every comparison behind the largest fixed-weight intersection.

[The separate audit](../src/ten_audit.cpp) screens the 120 parity decisions after time 72 by single steps on low bits. For every candidate of the prescribed weight it starts again at the original integer with GMP and checks survival. It recomputes both endpoints of every retained start, checks the sums and counts, and looks up partners directly for each published gap. [The Python checker](../src/check_ten_histories.py) reconstructs the rank lists for the example by enumerating arithmetic progressions and verifies the inequalities with integer or rational arithmetic.
