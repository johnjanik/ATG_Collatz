# Data guide for *Exceptional matching words*

[Research note](../output/pdf/exceptional.pdf) · [Original Equation (27)](../output/pdf/intermediate.pdf#page=26) · [Preregistration at ae07015](https://github.com/johnjanik/ATG_Collatz/blob/ae07015b6ef150e0f2064942c204406f77b9c42e/note/exceptional-preregistration.md)

## Scope and reproduction

The preregistration covers the original pair sum at 25, 27 and 31 and two deterministic designs at 33, 35, 37, 39 and 41. All eight complete shells were scanned. The spectral, interval, simultaneous occupancy, conditional parity and repeated split tests are exploratory. Every threshold uses the same denominator $N=|S|$ unless the definition explicitly conditions on a smaller population. An incidence counts one start in one eligible block. Merged histories keep their original multiplicities.

Run from the project root with Python 3.10 or later, NumPy, a little-endian machine, a C++17 compiler supporting OpenMP and unsigned 128-bit integers, and the repository's ReportLab and LaTeX setup for the paper.

| Command | Action |
|---|---|
| `make check-exceptional` | Check the eleven tables, the five predictions, small forward orbits, all interval endpoints and the analytic margins |
| `make reproduce-exceptional` | Rerun the full censuses and regenerate and verify the tables |
| `make exceptional` | Make three vector figures and build the paper |
| `make check-intermediate` | Check the preceding paper, including the original output mode of the shared pair counter |

The complete scan uses up to two threads per counter and is much slower than verification. The raw histograms, sign tables and projected cell arrays are transient build files. The integer word summaries below suffice to rebuild the reported statistics. Ordinary verification checks a direct small enumeration and the published totals. It does not repeat the large pair scan or the billion-start projection scan.

To rebuild the summaries from the committed word tables, run

~~~sh
python3 src/exceptional.py --reuse
python3 src/exceptional_masks.py
python3 src/exceptional_drift.py
python3 src/exceptional_splits.py
~~~

## Words, weights and distances

See [the earlier data guide](intermediate-data.md) for the survival, eligibility and parity conventions. Blocks are numbered from 0. The first parity bit occupies the least significant place in a word. The word is the parity code, while the entrance residue is its image under the inverse parity coding. Write $q=2^\ell$, $b=\lceil m/20\rceil$, $L$ for the number of whole outside letters and $A$ for the number of equal letters. Each ordered distant pair with $0.256m\le A<0.745m$ contributes $q4^b\binom A b/(N^2\binom Lb)$ to $K_{jx}$. Both start and exact terminal distances must pass. Use $t=2^{0.00159m}$.

| File | Rows | Contents |
|---|---:|---|
| [Word statistics](../data/exceptional_pairs.csv) | 3,328 | Occupancy, sign discrepancy, distance counts and two full moments per word |
| [Original population](../data/exceptional_pair_blocks.csv) | 24 | Contributions to Equation (27), word means and mass at seven thresholds |
| [Direct degrees](../data/exceptional_peaks.csv) | 640 | Independent scan at 25, including maximizing input and its exact terminal integer |
| [Spectral bounds](../data/exceptional_cores.csv) | 24 | Outward-rounded bounds of Theorem 1 and possible words |
| [Three integer orders](../data/exceptional_intervals.csv) | 3,328 | Exact counts passing every interval through the given input, middle or terminal value |

* In the word statistics, `n` is $n_x$ and `scaled` is $D_x\binom Lb(N2^a)^2$, where $a$ is the block's left cut and $D_x$ is defined on page 3. Pair counts exclude the diagonal. The two near counts include equality at their thresholds. Subtract both and add their intersection to recover the distant count. The columns beginning with `far_` split it by $A$ and are zero beyond $L$.
* The full moments sum $\binom A b$ and its square over all ordered pairs including the diagonal. In the direct scan the sum and peak are the total and maximum row sum of $\binom A b$ over restricted pairs. Multiply the peak by $q4^b/(N\binom Lb)$ for a degree.
* Divide the original lower and upper sums by $10^{12}$ and sum over eight blocks. The threshold columns count eligible rows in words whose $R_x=NK_{jx}/n_x$ reaches the indicated threshold. Numeric suffixes give hundredths. The final threshold is $t$. The spectral bounds use units of $10^{-9}$. A blank direct bound means the individual scan was only done at 25.
* In the interval table ties form indivisible atoms. The three marginal columns allow different rows to qualify in each order. The joint counts use the very same start in all three orders. A second sweep at the upper rational enclosure of $t$ reproduces the lower sweep.

## Deterministic projections

| File | Rows | Contents |
|---|---:|---|
| [Projection statistics](../data/exceptional_lists.csv) | 57,344 | Integer summaries for each word and each design |
| [Design comparisons](../data/exceptional_list_blocks.csv) | 80 | Maximum scores, occupancy bounds and mass at seven thresholds |
| [Joint counts](../data/exceptional_joint.csv) | 40 | Upper bounds from all ten selections and the simpler whole-block test |

Each design has five selections of size $b$, using the same $5b$ whole letters cyclically after the block. Within a word write $d_{iz}$ for the number of eligible starts with answer list $z$ to selection $i$. These full cells include close and diagonal matches. The tables summarize the complete cells as follows.

* The peak sum is $\sum_i\max_z d_{iz}$ and the square sum is $\sum_{iz}d_{iz}^2$. Multiply by $q4^b/(5N)$ for $P_x$ and by $q4^b/(5Nn_x)$ for $A_x$, respectively. The peak minimum is $\min_i\max_z d_{iz}$.
* The pass minimum sums each selection's occupancies in cells with $q4^b d_{iz}/N\ge t$, then minimizes over selections. The high minimum counts only high rows in those same cells. The joint table takes the lesser minimum of the two designs within each word before summing. These are upper bounds on intersections. The block-only column counts eligible rows in words with $qn_x/N\ge t$.
* Events count row–selection incidences at normalized score at least 1.02. High events count high rows in those same cells. For prediction 5 sum events over blocks 0 through 3 for a given design and divide by $20N$. All rows are eligible in these four blocks at the tested lengths.
* The scan checks all ten word sizes and high counts, then compares the four letter marginals of every position under the two designs. The degree and cell threshold comparisons use rational enclosures, with no rounding ambiguity. Rounded floating-point maxima are for display.

## Conditional tests across both experiments

| File | Rows | Contents |
|---|---:|---|
| [Half-word counts](../data/exceptional_masks.csv) | 64 | Marked language, whole-word threshold, two conditional checks and their intersection |
| [Conditional means](../data/exceptional_drift.csv) | 128 | Directional probabilities on the witness, by block and heavy or drop type |
| [Repeated splits](../data/exceptional_splits.csv) | 64 | Counts reaching the level requirement on the full block in either or both directions |

For the first two tables assign each marked word the heavy witness first, otherwise the earliest qualifying drop. With the mask of width $k$ chosen on page 14 the conditional test is $2^k n_x/\#\mathrm{parent}\ge2^{m/5000}$. The parent fixes every nonmasked bit of the block. Both halves use the same word. Each cut chooses the side with greater entropy cost.

The drift calculation uses the entire eligible table to predict each bit. Marginalize over positions beyond the witness before reading in either direction. The signed excess is positive toward odd for heavy words and toward even for drops. Values with suffix `_max_ppb` are floored in probability units of $10^{-9}$. The joint maximum first minimizes over the two readings on each word. Threshold counts weight by eligible starts.

The split calculation uses all words, irrespective of marking. In each direction reveal only $r=\lceil24\ell/25\rceil$ bits and count splits with an odd share strictly above $13/25$. A row passes with at least $\lceil\ell/25\rceil$ such splits. Peaks are numbers of splits. The joint test takes the minimum of the two counts on each row before thresholding or maximizing. High counts use the same eligible split probabilities. At every tested length $r=\ell$. A separate synthetic test exercises the omitted final bit and the equality case.
