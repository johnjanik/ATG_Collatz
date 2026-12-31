# Sparse parity on Collatz histories

[Paper](../output/pdf/sparse-parity.pdf) · [LaTeX](sparse-parity.tex) · [Preregistration fixed at a1f4c2d](https://github.com/johnjanik/ATG_Collatz/blob/a1f4c2dfcf858ee41450c7b620f4893f269d15fc/note/sparse-parity-preregistration.md)

The five forecasts were fixed before the new runs. The Hahn calculations, the investigation of the unusual family at 3,000, the fair second moments, the simultaneous sampling bound and all new analytic estimates are exploratory. The full-shell hypothesis is open.

## Reproduce from the repository root

* Run `make check-sparse-parity` to verify the saved summaries, selected exact populations, polynomial identities and bounds. Python 3.11+ with assertions enabled suffices.
* Run `make reproduce-sparse-parity` to rebuild the seven CSV files and check them. The scan uses C++17, GMP with C++ bindings, a 64-bit unsigned long and an unsigned 128-bit integer type. The registered seed streams are in the preregistration. No compiler-specific distribution object is used.
* Run `make sparse-parity` to rebuild the paper with Python ReportLab, pdfLaTeX and the repository's usual TeX packages. [The plot script](../src/plot_sparse_parity.py) writes four vector figures into the build directory.

The full repeat regenerated all seven tables byte for byte. The check is deterministic. Finite checks cover instances and arithmetic constants. In particular, neither the growth of graph marks nor the signed estimate in Equation (33) was assumed in generating or scoring the data.

## Populations and arithmetic

Use the shortcut map, with one halving per step including on odd inputs. Iterate through 1. Each shell start, accepted draw or eligible lift counts separately. At every cut up to 2m, the number of ones must satisfy $3^{W_i}\ge 2^i$. At the end of the past require $5W_{2m}<7m$. From the exact middle integer $Y=T^{2m}x$, record the next $n=2m$ bits, their weight $a$ and the actual endpoint $Z=T^{2m}Y$. Test $a\ge k$ by comparing $3^{5a+7m}$ with $2^{20m}$. Reflected means $a\le n-k$.

The [C++ scanner](../src/sparse_parity.cpp) grows the low input digits and prunes a shell prefix only upon a survival violation. Flipping the next input digit changes the current integer by $3^{W_i}$, which is odd. At depth $m$, add the fixed shell bit. The short integer size is safe since even the estimate $X_i+1\le(3/2)^i(X_0+1)$ uses fewer than 103 bits through $4m$ for $m\le30$. Pack each column of 64 eligible rows into a machine word. XOR and population counts evaluate all two-position signs.

At long lengths the program draws the zero positions of a fixed-weight parity word, inverts its affine equation modulo the required power of two and adds the shell bit. It iterates with 12-step tables on arbitrary-precision integers. For low residue $r$ and input $r+2^d v$ the exact next integer is $T^d r+3^{W_d(r)}v$. The entire quotient is retained. A family has ten free upper digits, so it tests all 1,024 integers from that progression. The generator and the phase of its partial shuffle are specified in the preregistration.

Use the common key (m, kind, batch). Indices start at zero.

| kind | batch | Unit |
|---|---|---|
| shell | 0 | Every eligible integer in the shell |
| slice | 0, 1 | 8,192 accepted draws with replacement at the prescribed first-word weight |
| family | 0 through 15 | All eligible completions of one surviving prefix sampled with replacement |
| pool | −1 | Sum of the 16 family histograms at this length, weighting by lift |
| slices | Combined | Both independent batches, used only in the exploratory fair table |

## Raw tables

* [Populations](../data/sparse_parity_populations.csv) has 115 rows. Proposals count full shell size, proposed weight words or attempts to find the next surviving prefix, according to kind. Eligible counts actual accepted rows. The three sums and first accepted start use hexadecimal. First means scan order, which need not be integer order.
* [Histograms](../data/sparse_parity_histograms.csv) records each occupied continuation weight and row count. Unlisted weights have zero count.
* [Masks](../data/sparse_parity_masks.csv) contains the positions, mask index and sum of the parity signs, before division by population. All pairs appear for the small shells. Each length uses a common list of 256 independent selectors for the two slice batches, with positions in draw order.

## Derived tables

[The scoring program](../src/sparse_parity.py) works with integers and rational numbers before decimal display. Each signed coefficient is the alternating binomial sum for $[v^j](1-v)^a(1+v)^{n-a}$. Division by $\binom nj$ gives $p_j(a)$. Long studies use $j=2\lfloor m/1000\rfloor$. The short ones use $j=0,2,4,6$.

* [Scores](../data/sparse_parity_scores.csv) gives population M, both tail counts and the exact numerator over $M\binom nj$. Positive and negative numerators include the signs. Left, middle and right split by $a<m$, $a=m$, $a>m$. Signed and absolute means average $p_j$ and $|p_j|$. Z is the signed mean multiplied by the square root of the denominator. Scaled columns divide the two means by $0.115^j$.
* [Selector statistics](../data/sparse_parity_selector_stats.csv) gives sign counts and averages of normalized mask biases. The scaled square is M times their mean square. At long lengths the 256-mask average is separate from the all-mask polynomial mean.
* [Hahn filters](../data/sparse_parity_filters.csv) gives the exact rational mean of $Q_d$ at $d=j$ with its normalization A, uniform subcritical error, constant term, sum of absolute weighted terms and sum of absolute coefficients. Only the last two columns remove signs. The paper gives the transform on pages 16–17.
* [Fair second moments](../data/sparse_parity_fair.csv) uses the largest observed $g=|a-m|$ in each population and its hit count. The reference columns integrate over the inclusive event $|a-m|\ge g$ under a fair binomial law. One sums probability and the other sums probability times $\binom nj p_j(a)^2$. This width was chosen after observing the experiment. Both reference columns can be verified by summing the complementary central interval instead.

## Registered forecasts

| Test | Observation | Outcome |
|---|---|---|
| 1 | At 26, 28, 30 the scaled squares were 1.023, 1.033 and 1.084. Each sign occupied over 35% of pairs. | Pass |
| 2 | Both signs occurred across the twelve batches. Maximum absolute Z was below 1.133. | Pass |
| 3 | No high or reflected rows among 98,304 accepted slice draws. Maximum scaled absolute mean below 0.03661. | Pass |
| 4 | Scaled squares on individual masks ranged from 0.880 to 1.149 after rounding. Mean absolute mask bias exceeded 2,800 times the absolute all-mask mean in every batch. | Pass |
| 5 | All 96 families had eligible rows. Each length had both signs and absolute pooled scaled mean below 0.000225. | Pass |

## Independent checks and limits

[The checker](../src/check_sparse_parity.py) iterates individual steps over complete shells 18 and 20 and all lifts in families (1000, 0), (2000, 0) and (3000, 12). It compares all three integer sums, counts and weight distributions, and all pair signs in these two shells. It reproduces the MT19937-64 streams in Python with a lazy shuffle, checks all mask lists, first accepted slice starts, surviving family prefixes and first eligible lift membership. It verifies every reported Krawtchouk numerator by recurrence, checks discrete polynomial identities on small grids and compares the Hahn transform with its weight-space evaluation on every reported population. [The rate certificates](../src/sparse_parity_bounds.py) use the rational logarithm enclosures from [the prior project](../src/post_mark_bounds.py).

For family 12 at 3,000, take the low 2,990 digits of its recorded first accepted start. Add $2^{3000}+1009\cdot 2^{2990}$ to obtain the reported exceptional lift. It has 3,190 continuation ones. Its contribution on the original score scale is +10.69056. Omitting it and recomputing the denominator gives −0.91136. This was a diagnostic. The preregistered totals include the lift.

The short census has degree zero in Theorem 15. Neither long design samples the whole eligible population. The reference scaling uses a fair independent-word calculation with no assertion that surviving Collatz words follow it. In particular, a large standardized value is not automatically a Gaussian tail event. See Theorem 17 of the paper.
