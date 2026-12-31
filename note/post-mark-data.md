# Data for signed drift after the mark threshold

[Paper](../output/pdf/post-mark.pdf) · [Frozen protocol at 5264a57](https://github.com/johnjanik/ATG_Collatz/blob/5264a5780ca6d14bf9d981a6486da53a5c2d6c34/note/post-mark-preregistration.md) · [Initial question on page 7](../output/pdf/paths-review.pdf#page=7) · [Forecast checks](../src/check_post_mark.py)

The experiment distinguishes a **complete enumeration** of six small shells from **sampling at fixed input weight** at twelve larger lengths. The first uses the original mark rule. The second uses an individual crossing rule. Both retain the exact integers and count one vote per start, including starts whose trajectories merge. The sufficient bound in Equation (22) of the paper remains open. Neither experiment measures its full asymptotic population.

## Registered outcomes

Each forecast is scored as the conjunction in the frozen protocol. Four of five held.

| # | Result | Observation |
|---|---|---|
| 1 | Held | At $m=22,24,26$ both half-word moments were below $2^{Rm}$, where $R=0.002366768269\ldots$. The largest of the six was 1.000627 rounded. |
| 2 | Failed | The predicted ratio of identical $V$ pairs to self-pairs exceeded 2. The observed ratios were $10661/10383$, $33487/32627$ and $124462/119924$. Distinct starts added just 2.6–3.8% to the diagonal. |
| 3 | Held | The full signed score was negative and larger in absolute value than the restricted score at all three lengths. |
| 4 | Held | Through $m=384$ the largest batch deviation from the fair crossing probability was 0.008396 rounded, below 0.03. In both batches the frequency at 768 was less than one quarter of its value at 128. |
| 5 | Held | The pooled full score was negative at each tested length through 384. At 768 and 1024 combined, 320 of 32,768 accepted draws crossed. Zero reached the high threshold. The forecast required at least 10 crossings and fewer than 5 highs. |

A negative full score means the mean reference tail at entry exceeded the observed high fraction. It does not give a limiting sign. The fair comparison describes independent fair bits. The signed score uses a different reference parameter, $p=11/20$.

## Population, weights and entry

Take $T(x)=x/2$ for even inputs and $(3x+1)/2$ for odd inputs. Continue through 1. Write $L=2m$, $W_j$ for the number of odd inputs in the first $j$ iterations, $\alpha=\log_2 3$, $\theta=2/\alpha-0.7$ and $k=\lceil L\theta\rceil$. For $2^m\le n<2^{m+1}$ the start belongs to $S$ if $3^{W_j}\ge 2^j$ for every $j\le L$ and $5W_L<7m$. Let $Y=T^Ln$ and $Z=T^{2L}n$. The continuation bits are $b_i=T^iY\bmod 2$ and $a_i=\sum_{h<i} b_h$. Write $U$ and $V$ for the first and second $m$ bits, respectively. A high start has $a_L\ge k$.

* **Complete shells.** The [enumerator](../src/post_mark.py) lifts the low input bits recursively, rejecting failed prefixes. The six shells contain 231,191 eligible starts. Every initial active state of size $z$ satisfies $2^{11m}z^{2000}<N^{2000}$. Since $r=\lceil0.0015m\rceil=1$, every start earns an automatic mark at the first query and votes from $i=1$. The later graph decisions cannot change that flag. These lengths give no evidence on repeated graph marks.
* **Prescribed slice.** In each batch $b=0,1$, initialize Python 3.12 `random.Random` with `861972000 + 10*m + b`. With $w=\lceil(2/\alpha-1/2)m\rceil$, use `sample(range(m), m-w)` for the zero positions of the first $m$ parities. Invert their affine word to recover the unique shell start and accept exactly on $S$. Sampling is with replacement. There were 819,930 proposals and 172,032 accepted draws. Each batch ends at 8,192 accepted through 1024 and 4,096 thereafter. Use the first $i\le L$ with $100(20a_i-11i)\ge27m$, including the vote at $i$ if $i<L$. This measures the level in Proposition 2. The full graph on $S$ is unavailable here.
* **Fair walk.** At each step advance Pascal's recurrence on the counts of words that have never crossed. Drop counts reaching the level. Subtract the number left at $L$ from $2^L$ and divide by $2^L$. This is an exact finite comparison, with no assumption that genuine trajectories have this law.

## Tables and exact reconstruction

| Tables | Contents |
|---|---|
| [Complete shells](../data/post_mark_short.csv) · [Sample batches](../data/post_mark_long.csv) | One record per length and batch. The complete shell has `batch=-1`. `draws` counts proposals for the sample and eligible rows sent to the audit for the complete shell. `N` is the number retained, `B` the high count, `k` the threshold and `crossings` the number entering. `fair_crossing` is blank for the complete shell. |
| [Complete events](../data/post_mark_short_events.csv) · [Sample events](../data/post_mark_long_events.csv) | Sparse counts by `m,batch,i,a` immediately before bit $i$. `entries` counts first entries. `band_signed_units` sums $20b_i-11$ over included votes within the band. Missing cells have both counts zero. Entries at $i=L$ have no vote. |
| [Distances](../data/post_mark_distances.csv) | Exact ordered pair counts at every Hamming distance for both sides of each complete shell. Self-pairs are included. Side $U$ uses $S$. Side $V$ uses only rows with $\mathrm{wt}(U)<\theta m$. |
| [Moments](../data/post_mark_moments.csv) | `rows` is the side population, `equal_pairs` the distance-zero count. `equal_weight`, `close_weight` and `full_moment` sum the weighted contributions for $d=0$, $d\le\lfloor m/20\rfloor$ and all $d$, respectively. Both sides divide by the square of the full shell count. |
| [Pooled sample](../data/post_mark_pooled.csv) | Totals at each length for accepted starts, crossings and highs, followed by the crossing rate, fair comparison and equal-batch means of printed scores. |

In the two batch tables, `first_weight_sum` and `second_weight_sum` sum the weights of $U,V$. The field `largest_initial_state` is the greatest frequency of any $W_L$. It certifies automatic entry only for the complete population. The integer sums `sum_n,sum_Y,sum_Z` check the starting, middle and terminal values. The long tables use `N` and `B` for accepted draws and their highs, so their ratio refers only to that sample.

The score columns use the denominator $N$ including all nonentrants. Each first entry $(i,a)$ contributes $\Pr(\mathrm{Bin}(L-i,11/20)\ge k-a)/N$ to `entry_credit`. Every observed high enters. Telescoping gives `full` equal to $B/N$ minus that credit. For `band` include only positions with $|100(k-a-1)-55(L-i-1)|\le m$. With $t=L-i-1$ and $j=k-a-1$, multiply each signed unit in the event table by

$$
\frac{20^i\binom{t}{j}11^j9^{t-j}}{N\,20^L},
$$

taking zero outside $0\le j\le t$. The event tables and high counts therefore suffice to reconstruct all three scores. Thresholds, binomial numerators and endpoint sums use integers. The individual batch ratios are printed to 20 significant digits.

The [C++ counter](../src/post_mark_distance.cpp) squares the Walsh transform of word multiplicities, groups by degree $j$, and uses coefficients of $(1-X)^j(1+X)^{m-j}$ to recover the distance histogram. Each ordered pair at distance $d$ contributes $28^{m-d}22^d/(25^mN^2)$ to its moment.

## Reproduction

Run from the repository root with Python 3.12 and assertions enabled. Regeneration requires a C++17 compiler with 128-bit integers. The largest Walsh array occupies 256 MiB. Building the paper uses ReportLab with its bundled Vera fonts and pdfLaTeX.

- `make check-post-mark` runs the [integer and rational certificates](../src/post_mark_bounds.py) and checks the archived results. The direct checks enumerate the shells at 16 and 18, verify single-bit votes there and for the first eight accepted starts in every long batch, count all pairs through 20 and enumerate fair words through 8. The checks also reconstruct the scores from the event tables.
- `make reproduce-post-mark` regenerates all seven tables, scores all five registered predictions and runs the rate certificates. A second full run reproduced the seven CSV files byte for byte. The failed prediction is part of the expected result.
- `make post-mark` rebuilds the [figures](../src/plot_post_mark.py) and the [paper](post-mark.tex).

The estimates for inverse multiplicities, the synchronized pair restrictions and the construction of false joins are analytical developments after registration. The observed moment values provide no bound uniform in $m$.
