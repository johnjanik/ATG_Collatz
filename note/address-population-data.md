# Data guide for *Which high-weight histories recur?*

[Report](../output/pdf/address-population.pdf) · [Preregistration as pushed before the census](https://github.com/johnjanik/ATG_Collatz/blob/7240a87653c99fc04efd8eee14b37c145bfca1ac/note/address-population-preregistration.md) · [Original Corollary 3](../output/pdf/address-packing.pdf#page=15)

## Reproducing the results

From the repository root, use a C++17 compiler with OpenMP and unsigned 128-bit integers, Python 3 with the repository dependencies, and the usual TeX and ReportLab setup for the paper.

    make check-address-population
    make reproduce-address-population
    make address-population

The first command verifies the committed tables and the analytic margins. The second repeats the complete census, the separate pair study and the checks. The third builds the plots and PDF. To rerun only the pair study use `make reproduce-address-pairs`. The primary scanner holds the largest shell's qualifying starts in memory, several GiB in this run. Its regenerable intermediate file is `build/address_population.raw`. The plots are regenerated under `build/` from the tables below.

[Primary scanner](../src/address_population.cpp) · [Table driver](../src/address_population.py) · [Separate pair scanner](../src/address_pair_counts.cpp) · [Pair summary](../src/address_pair_counts.py) · [Independent checks](../src/check_address_population.py) · [Figures](../src/plot_address_population.py)

## What counts as an observation?

Use $T(x)=x/2$ for even $x$ and $(3x+1)/2$ for odd $x$. Follow each integer $2^m\le n<2^{m+1}$ through $4m$ steps, including visits after 1. Write $X_i=T^i n$, $W_i$ for the number of odd inputs before $i$, $\alpha=\log_2 3$, and $s_i=\alpha W_i-i$. Merged paths retain one observation per starting integer. The scanner skips a branch only when its earlier conditions fail.

* $S$ consists of starts satisfying $s_i\ge0$ for $0\le i\le 2m$ and $5W_{2m}<7m$. Write $N=|S|$.
* The high set is the subset with $W_{4m}-W_{2m}\ge k=\lceil2m(2/\alpha-0.7)\rceil$. Its size is $B_m$. The column named B in the first three tables counts this set.
* $H$ also requires $s_i\ge-0.74m$ throughout. The address study further requires $s_t\le0.294m$ at the suffix entrance. The denominator in the preregistered address rates uses **all** of $H$ before this last restriction.
* Block $j=0,\ldots,7$ begins at $i_j=2m+\lfloor 2mj/8\rfloor$ and has length $\ell_j=i_{j+1}-i_j$. Its residue is $X_{i_j}\bmod 2^{\ell_j}$. The set $V_j$ of starts still eligible by weight satisfies $W_{i_j}-W_{2m}+4m-i_j\ge k$ within $S$. The last condition uses no information after the cut.

All membership thresholds are evaluated by integer power comparisons. The saved counts are integers, while ratios, forecasts and logarithms are displayed in floating point. All seven lengths $20,24,28,32,36,38,40$ are present. The last five are the primary lengths and the two largest are pooled by adding raw counts where preregistered. Records inside a shell need not be independent.

## Shell and block tables

| Table | Rows | Contents |
|---|---:|---|
| [Shells](../data/address_population_shells.csv) | 7 | Survival through $m$, then $N,B_m,|H|$, the height-restricted H count (clipped), $k$, the fair binomial tail as a fraction, the ratio of $B_m/N$ to that tail, and $G$ for all three populations |
| [Blocks](../data/address_population_blocks.csv) | 168 | Start time, length, total count, sum of squared bin counts, largest count, $K,F$, and peak divided by the mean |
| [Bins](../data/address_population_bins.csv) | 22,272 | Every residue with its counts in $S$, the high set, $H$ and $V_j$ |
| [Dispersion](../data/address_population_dispersion.csv) | 56 | Counts in $V_j$ and its complement in $S$, three terms of the centered sum of squares, and each population's $F$ |

For bin counts $c$ of total $P$ in $q=2^{\ell_j}$ bins, $K_j=q\sum c_x^2/P^2$, $F_j=P(K_j-1)/(q-1)$ and $G=\sum_j\log_2 K_j/(2m)$. The reference value of one for $F$ is the expectation under independent uniform allocation to bins.

The split by $V_j$ was added after the six comparisons. Both the split and its dispersion table are exploratory. With $u,v$ the two vectors of bin counts centered at their respective means, the three columns Vviable, Vblocked and cross are $q\sum u_x^2$, $q\sum v_x^2$ and $2q\sum u_xv_x$. Their sum is $q\sum c_x^2-N^2$ for $S$. A blank dispersion denotes an empty component.

## Address tables

Set $d=\lfloor0.69m\rfloor$, $t=2m-d$, $\sigma=\lfloor0.62m\rfloor$, $(w,u,v)=(W_\sigma,W_t,W_{2m})$ and $s=X_t\bmod 2^d$. The coarse group is the integer key $((64s+w)64+u)64+v$. The low three base-64 digits in increasing order are $v,u,w$. The remaining quotient is the suffix code $s$.

Use $R=X_\sigma\bmod 3^j$ with $j=w+u-\lfloor(\sigma+m)/\alpha\rfloor$. Here $j$ is the address depth, separate from the block index. At $m=24$ the initial scanner assertion $j\le w$ failed. Rounding permits $j=w+1$. The assertion was removed, preserving the registered formula on the actual integer, including its exact quotient. No depth was clipped and no starts were excluded on this basis.

Pair consecutive continuation parities into $m$ letters. Bit $i$ of lo and hi gives the first and second parity of letter $i$, starting at bit zero. Their two bit counts and the count in their intersection determine the four-letter histogram. Refined groups also require this histogram to match.

| Table | Rows | Contents |
|---|---:|---|
| [Screens](../data/address_population_screens.csv) | 14 | One coarse and one refined row per shell. The columns give selection count, groups containing three distinct addresses, starts in those groups, passing start–selection pairs, distinct passing tuples, coarse forecast, and passage rate |
| [Examples](../data/address_population_examples.csv) | 8 | One witness triple per nonzero shell and test, with its addresses and number of selections agreeing on all three rows |
| [Refined starts](../data/address_population_refined.csv) | 39 | Every row of the 13 refined groups with three addresses, before choosing positions. Includes both parity planes and the exact terminal $Z=X_{4m}$ |
| [Partners](../data/address_population_partners.csv) | 7 | Exploratory count of refined groups and starts, passing (group, selection, list) triples, and unordered pairs of such triples with different suffixes but equal $w,u,v$, histogram, selection and list |

A selected list records the letters on one $b=\lceil m/20\rceil$ subset $U$ of positions. A passing start needs at least three different $R$ values in the same group and selected list, counting its own. Count an anchor at most once per $U$, even if many triples witness it. The column selected_addresses further collapses to (group, $U$, list, $R$). Its loss of labels prevents interpreting it as an upper bound for the original address count. The screen on **starts** is necessary for that population. It omits several original labels, the four cross comparisons and their exclusions. Even the two-suffix search is a necessary test only.

The coarse forecast keeps each group and its address multiplicities fixed. Conditional on an anchor's list, a different address with $c$ starts matches at least once with probability $1-(1-4^{-b})^c$ under independent uniform letters. Sum the probability that at least two such addresses match over anchors and multiply by the number of selections. No refined forecast was registered.

## Direct pair study

[Outside agreement counts](../data/address_population_pairs.csv) has 520 rows. This follow-up was designed after the main comparisons. It exhausts $m=20,24,28$ in a second program that iterates individual shell inputs. Each ordered pair of **different** starts in $V_j$ is counted for each block where their residues match. The column outside is the number $L'$ of whole letters disjoint from the block, and $A$ counts agreements on those positions. A straddling letter is excluded. The four counts are all such pairs, pairs with both starts high, pairs distant in both coordinates, and pairs both high and distant.

Distant pairs satisfy $|n-n'|>2^{0.47m}$ and $|Z-Z'|>2^{0.25m}$. For Equation (24), sum the far column over $A\ge0.237m$ with weight $4^b\binom A b/\binom{L'}b$ and multiply by $2^{\ell_j}/N^2$. The shifted binomial probability on page 27 normalizes this sum by the actual distant pair count. The last two printed columns of the pair driver give this reference probability and the observed-to-reference ratio. The driver retains exact rational arithmetic until printing.

The checker independently compares small orbits, selection unions and distant pairs. It also recovers the total pair counts from the primary bin table for each of the 24 blocks, checks the 39 refined integer histories and verifies the strict entropy and spacing margins with rational bounds. The censuses do not establish a limiting rate.
