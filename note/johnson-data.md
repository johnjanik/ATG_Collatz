# Johnson products, LP certificates and integer pair counts

[Paper](../output/pdf/johnson.pdf) · [Pre-registered predictions and design](https://github.com/johnjanik/ATG_Collatz/blob/907c16c32b565596e75f0b62ff395de3ded7096e/note/johnson-preregistration.md) · [Original Equation (22)](../output/pdf/post-mark.pdf#page=18) · [Verification code](../src/check_johnson.py)

The comparison uses three different populations. The exact LP certificates concern a relaxation on two equal slices. The uniform calculation concerns all words on those slices. The integer census uses actual high starts and their trajectories with coarser labels than the asymptotic problem. The census does not select on graph marks.

## Outcomes

All five forecasts held. The reported comparisons were fixed at revision 907c16c. The simultaneous tail inequality, degree cutoffs, residue count, false-match theorem and sparse selector test were derived later.

| Forecast | Observation |
|---|---|
| 1 | The limiting uniform rate exceeds $R$ by between 0.0000010146 and 0.0000010147. Its maximizing distance fraction is 0.433977942785… . |
| 2 | At window length 24 and population exponent 0.60 the objectives divided by the target range from 0.75901 to 7.03621 on $U$ and from 0.76872 to 7.07732 on $V$. Increasing the exponent to 0.792 lowers the $U$ maximum to 1.67753. |
| 3 | In J groups at 24, 26 and 28, the largest absolute relative error was below 0.182% on the tested sides. The forecast limit was 3%. |
| 4 | In Q groups on the same shells, all weight-only predictions were exceeded by more than 34%. Each absolute relative error fell by more than half when the reference incorporated the three boundary residues. |
| 5 | At 26 and 28 all four Q comparisons retained over 99.99% of the in-band kernel weight after the integer tests. The forecast required over 90%. |

## Linear programs

[Uniform rates](../data/johnson_rates.csv) · [Optima](../data/johnson_lp.csv) · [Rational certificate bases](../data/johnson_bases.json) · [Model and solver](../src/johnson_lp.py)

For each window length $b$ use $w=\lceil\theta b\rceil$, $\theta=2/\log_2(3)-0.7$. Two windows give $m=2b$. The Johnson distance in a window is half the binary distance. The kernel is $K(d)=28^{m-d}22^d/25^m$. The open intervals in $d/m$ are $(0.125,0.464)$ on $U$ and $(0.042,0.464)$ on $V$.

- In the rates table, `full_rate` is the per-bit log of the one-window uniform kernel mean minus $E=0.075(w/b-\theta)$. The field `band_rate` uses two windows and the $U$ interval, with the same correction. The column `band_share` is the retained fraction of the full weight. The column `excess` subtracts $R$ from `band_rate`. The sums use integers and the logs are displayed in floating point.
- In the LP table, `M` is $2^{\lfloor m c\rfloor}$ with $c=$ `permille` divided by 1000. The field `ambient` is $\binom bw^2$. The `_raw` columns report the extrema and the random distinct-subset benchmark before multiplication by $2^{-mE}$. All include the self-pairs in the denominator $M^2$. The `_ratio` columns divide the corrected values by $2^{Rm}$. The two signs of the objective at each of the 28 settings give 56 exact rational optima. An LP extremizer need not be realizable by a code or a Collatz population.
- Each JSON key has the form `b-permille-side-sign` with sign $-1$ for minimization and $+1$ for maximization. The three lists give basic columns, columns at the upper bound and tight rows. Distances and degrees use lexicographically ordered combinations with replacement from 0 through $b-w$. Columns omit the fixed diagonal. The first row enforces the total. The verifier constructs the rational primal and dual, checks every constraint and confirms equality of their objectives before display rounding. The archived bases suffice to verify the optima without a numerical solver.

The reference for a random subset multiplies the total in-band weighted valency by $(M-1)/(M(\mathrm{ambient}-1))$. The distance restrictions appear only in the objective. Omitting the diagonal from the full Delsarte law would violate projection positivity.

## Integer census

[Shell counts](../data/johnson_shells.csv) · [Class histograms](../data/johnson_pairs.csv) · [Pair-weighted means](../data/johnson_means.csv) · [Enumerator](../src/johnson_pairs.cpp) · [Thresholds](../src/johnson_thresholds.py) · [Reference calculations](../src/johnson_data.py)

Use the shortcut map $T(x)=x/2$ on evens and $(3x+1)/2$ on odds. Start at $2^m\le n<2^{m+1}$ and continue through 1. Write $W_i$ for cumulative odd inputs and $s_i=W_i\log_2 3-i$. The set $S$ passes $s_i\ge0$ for $i\le2m$ and $5W_{2m}<7m$. The next $2m$ parities form two halves $U,V$. Call a start high when these have total weight at least $\lceil2m\theta\rceil$. The subset $H$ of high starts also satisfies the floor $s_i\ge-0.74m$ through $4m$. Assign it to $U$ if that half has weight at least $\theta m$, otherwise to $V$.

- The shell table contains the counts `N,B,H,U,V` and integer sums over $H$ of $n$, $Y=T^{2m}n$ and $Z=T^{4m}n$. Radii are the integer parts of $2^{0.37m}$ and $2^{0.396m}$. A simultaneous failure at any time with both rows active removes the pair. At query $i$ activity requires $20(W_{2m+i}-W_{2m})\ge11i$. All high rows are active at the terminal query, where the larger radius applies.
- The class table groups first by `m,side,group,w1,w2,residues`. The two weights refer to consecutive windows of length $m/2$ in the assigned half. In J the residue field is $-1$. In Q it equals $36r_0+6r_1+r_2$ for the actual entrance, middle and exit residues modulo 6. Each row gives a class size `rows`, two Johnson distances `j1,j2`, the number `pairs` of ordered pairs of distinct starts there and the number `separated` passing all integer comparisons. Empty distance cells are omitted except that each class includes $(0,0)$. Two different starts with identical words remain distinct. To check the full Delsarte inequalities add `rows` at $(0,0)$ to restore the self-pairs.
- In the means table `cells` counts all classes and `nontrivial` counts those with at least two starts. The fields `equal,open,kept` count identical words, pairs in the side interval, and those also separated. The denominator for `full,band,after` is always the number of ordered pairs of distinct starts before any distance test. They use all pairs, in-band pairs, and in-band separated pairs in their respective numerators. The column `retained` is `after/band`. All empirical means omit $E$ as registered.
- Reference means use the observed weight $c(c-1)$ of each class of size $c$, then draw two independent formal words inside that class. The `J_` fields use the window weights alone. The `local_` fields also impose each boundary congruence in Q. In J both references coincide. Errors always use `full/predicted - 1`. The two `_band` predictions use the distance interval alone.

In a local reference window the affine constant starts at zero. Appending parity $u$ at index $j$ sends $C$ to $3^u C+u2^j$ modulo six. The reference recurrence keeps both weights, both constants and the distance. A word of weight $w$ is retained when $3^w r_{\rm in}+C\equiv2^b r_{\rm out}\pmod6$. No separate height or graph test is added to the reference. This local comparison does not include exact equality to a surviving past.

## Replay

Run from the repository root with assertions enabled. Python 3.12, SymPy 1.14 and SciPy 1.17 were used here. Regeneration also requires a C++17 compiler supporting unsigned 128-bit integers. The paper uses pdfLaTeX and ReportLab with its bundled Vera fonts.

- `make check-johnson` verifies the archived results without repeating the large census or using HiGHS. It reconstructs the rational certificates, checks all product inequalities on the actual classes, verifies the moment comparison on all three nonempty subsets of the two windows at $q'=3/4$, checks direct pair counts through 22 and tests the reference polynomials. The sparse polynomial checks use formal weights, with no claim of observations at those lengths.
- `make reproduce-johnson` regenerates all five CSV files and the basis file. The search uses HiGHS through `highspy` if installed or the HiGHS binding in the tested SciPy version. Other versions can propose different valid bases. Each candidate must pass exact verification. A second full run reproduced all six files byte for byte in this environment.
- `make johnson` generates the [vector figures](../src/plot_johnson.py) and builds the [LaTeX source](johnson.tex).

The records include 763,364 eligible starts. The arithmetic tests cover six complete shells at the specified coarse labels. Theoretical restrictions on graph marks and the growing schedule in the asymptotic theorem were not measured in this census.
