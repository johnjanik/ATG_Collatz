# Data guide for *Intermediate agreement in Collatz histories*

[Research note](../output/pdf/intermediate.pdf) · [Original Equation (27)](../output/pdf/address-population.pdf#page=29) · [Preregistration at 32f1336](https://github.com/johnjanik/ATG_Collatz/blob/32f1336a0171132f97297a16c89a9eb2c65676e8/note/intermediate-preregistration.md)

## Scope and reproduction

The five registered predictions concern the complete shells at $m=29,30,32$ and all eight blocks. The earlier data at $20,24,28$ are for validation. The narrower interval, the sign calculations at six lengths and the tests within each block word are exploratory. No inference of independence between pairs or blocks is used.

Use Python 3.10 or later, a C++17 compiler with OpenMP and unsigned 128-bit integers, and the repository's ReportLab and TeX setup for the paper. Run from the repository root.

| Command | Action |
|---|---|
| `make check-intermediate` | Check all seven tables, compare independent small examples, score all five forecasts and verify the analytic margins |
| `make reproduce-intermediate` | Run both complete scans and verify |
| `make reproduce-intermediate-pairs` | Rebuild the first three tables only |
| `make reproduce-intermediate-spectrum` | Rebuild the last four tables only |
| `make intermediate` | Generate the four vector figures and compile the note |

The two scans each use up to two threads. The ordinary verification does not rerun the largest shells. The commands below reconstruct all four summary tables from the three committed integer tables. The last command repeats the separate comparison against all earlier pair histograms, including 24 and 28.

```sh
python3 src/intermediate.py --reuse
python3 src/intermediate_spectrum.py --reuse
python3 src/intermediate_local.py
PYTHONPATH=src python3 -c "import check_intermediate as c, intermediate as s; m=(20,24,28); c.compare_old(s.read_hist(s.census(m)),m)"
```

[Pair scanner](../src/intermediate_pairs.cpp) · [Conditional laws and forecasts](../src/intermediate.py) · [Sign scanner](../src/intermediate_spectrum.cpp) · [Energy calculation](../src/intermediate_spectrum.py) · [Local bounds](../src/intermediate_local.py) · [Checks](../src/check_intermediate.py) · [Figures](../src/plot_intermediate.py)

## Which pairs count?

Use the shell $2^m\le n<2^{m+1}$, the map $T(x)=x/2$ for even $x$ and $(3x+1)/2$ for odd $x$, and $X_i=T^i n$. Continue through 1. Let $W_i$ be the number of odd inputs before step $i$. The set $S$ requires $3^{W_i}\ge 2^i$ through $2m$ and $5W_{2m}<7m$. Write $N=|S|$. The high count $B_m$ additionally requires $W_{4m}-W_{2m}\ge k$, where $k=\lceil 2m(2/\log_2 3-0.7)\rceil$.

For block $j=0,\ldots,7$, measure the bit range $[a,a+\ell)$ of the continuation from $2m$, using cuts $\lfloor 2mj/8\rfloor$. Eligibility in $V_j$ requires $W_{2m+a}-W_{2m}+2m-a\ge k$ within $S$. Matching means identical block parities, equivalently equal entrance residues modulo $q=2^\ell$. The two-bit letters start at even continuation positions. Of the $L$ whole letters outside the block, $A$ agree. Omit any straddling letter. The prefix bit of a straddler still affects eligibility.

Count ordered pairs once per matching block, retaining each starting integer after mergers. A distant pair has both $|n-n'|>2^{0.47m}$ and $|X_{4m}-X'_{4m}|>2^{0.25m}$. The integer thresholds and shell tests are checked by integer powers. For $b=\lceil m/20\rceil$ the weight is $w(A)=4^b\binom{A}{b}/\binom{L}{b}$. All normalized pair sums use $q/N^2$ even when the eligible set shrinks.

## Registered measurements

| File | Rows | Contents |
|---|---:|---|
| [Pair counts](../data/intermediate_pairs.csv) | 653 | One record per $(m,j,A)$ with the two distance exclusions and their intersection |
| [Reference laws](../data/intermediate_reference.csv) | 653 | Integer counts for each model, rational weights and per-agreement contributions |
| [Block comparisons](../data/intermediate_blocks.csv) | 24 | Normalized estimates, reference expectations and diagnostics |

In the first table, `left,length,outside` are $a,\ell,L$, `B` is $B_m$, `viable` is $|V_j|$ and `peak` is the largest occupancy of one matching word. The column `pairs` excludes the diagonal. The near counts include equality at the respective threshold. Thus `far = pairs - near_start - near_end + both`.

Divide each model's integer counts by their sum within the block. The fair count is $\binom LA 3^{L-A}$. The eligible count uses the two eligible prefixes in Proposition 1 and independent disagreements after the block. Its sum is $4^{L-\lfloor a/2\rfloor}T(a,k+a-2m)^2$, where $T(d,h)=\sum_{v\ge h}\binom dv$. The common factor from unrestricted suffix choices cancels. Both references fix the observed total number of matched distant pairs. Neither simulates terminal separation. The `middle` flag is $0.237m\le A<0.8m$. Summing `K_piece` within a block recovers `K_mid`.

* `K_far` uses unit weight on all distant matches. `K_weighted_far` uses $w$ on the same pairs. `K_all` uses $w$ on **all** matches in $V_j$, including the diagonal.
* `K_mid` uses $w$ on distant matches in the registered interval. `K_half` is the portion with $A\ge0.5m$. The additional `K_central` uses the narrower interval $0.256m\le A<0.745m$ from Theorem 6. It enters none of the forecasts.
* `p0,pV` are model means of the weight times the registered flag. The ratios `R0,RV` divide `K_mid` by `K_far` times the respective model mean. The distances `TV0,TVV` are half the sum of absolute differences for the full distribution of $A$ on matched distant pairs.

## Exploratory sign calculations

The lengths are $29,30,32,36,38,40$. Each has $b=2$. At the three largest lengths we compute upper bounds without filtering out near or diagonal matches. These are bounds for the exact terminal test by positivity. They do not measure the distant histogram there.

| File | Rows | Contents |
|---|---:|---|
| [Pooled sign counts](../data/intermediate_spectrum.csv) | 414 | Exact sums grouped by the sign's support and location |
| [Energy and discrepancy](../data/intermediate_energy.csv) | 48 | Full weighted counts and deviations from the eligible fair law |
| [Matching words](../data/intermediate_local.csv) | 23,296 | Eligible occupancy and exact nonconstant discrepancy for each word |
| [Degree bounds](../data/intermediate_screen.csv) | 48 | Outward-rounded upper bounds from Theorem 12 |

A sign is a choice of a nonempty subset of bits in each supported letter. In the pooled table, `letters` is the number $s$ of supported letters, `post` counts those after the block, and `prior_bits` counts chosen bits before it. The constant sign has $s=0$. For each matching word $x$, $T_x(\chi)$ is the sum of that sign over its eligible rows. The last three columns count the $(x,\chi)$ terms, sum their values and sum their squares. The latter two use the individual $T_x(\chi)$ before pooling.

The energy file reports the full pair sum from Equation (7). The field `fair` is $J_j$ from page 9, using the unconditional mass of eligible fair words. The squared discrepancy $\mathcal D_j$ centers each sign sum at $N g_\chi/q$. The support contributions `D0,D1,D2` sum to it. The expected discrepancy for $N$ independent fair words is `independent`, and `dispersion` divides the observed discrepancy by that expectation. All ratios and probabilities use rational arithmetic until decimal output.

The local table uses the parity word with the earliest bit least significant. Its ordering can differ from the entrance residue ordering. For each word, `scaled` is the integer $D_x\binom Lb(N2^a)^2$, with $D_x$ from page 25. Dividing by that denominator and averaging over all $q$ words gives exactly `D1 + D2`. The scanner's per-word intermediate sums in `build/intermediate-local.raw` are regenerable. Compression verifies that they recover every entry of the pooled table.

Divide `threshold_down` and `degree_up` by $10^8$. The former rounds down the degree-six Taylor lower bound for $\exp(0.00159m\cdot0.693147)$. The latter rounds the two terms in Equation (25) up separately by integer comparisons, then takes their maximum over words. The `possible_words` column counts occupied words whose bound reaches the rounded threshold. For those words `possible_starts` adds the integer parts of the upper counts in Equation (26) at the lowered threshold. The other words contribute zero. Summing across blocks can count one start more than once. A positive bound need not be attained. A zero rules out even a first-round survivor in the corresponding block.

The checks separately recompute sign sums and selected-list frequencies for three blocks at $m=21$, with aligned and unaligned cuts. At shared lengths both scanners agree exactly on the full weighted count. The local certificates concern a finite threshold test. The population estimate in Theorem 10 also has an asymptotic error and cannot be evaluated by assuming that error is small here.
