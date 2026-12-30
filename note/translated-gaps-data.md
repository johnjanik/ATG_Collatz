# Multiplicities at translated gaps

[Research note](../output/pdf/translated-gaps.pdf) · [Preregistration](translated-gaps-preregistration.md) · [Scanner](../src/translated_gaps.cpp) · [Checks](../src/check_translated_gaps.py)

## Reproduction

Use GNU Make, C++17 with OpenMP and unsigned 128-bit integers, and Python 3.10 or newer with the repository dependencies including NumPy. The paper uses ReportLab and pdfLaTeX. Run from the repository root.

```sh
make check-translated-gaps
make reproduce-translated-gaps
make translated-gaps
```

The first command verifies the complete tables and runs literal small-shell comparisons. The second repeats the registered scan, exploratory calculations, extended probes and checks. It uses at most two scanner workers. It can take tens of minutes. The last command builds the charts and paper. To repeat only the analysis and skip both large scans, run the following commands in order.

```sh
python3 src/translated_gaps.py --reuse
python3 src/translated_rank.py
python3 src/translated_residues.py
python3 src/translated_early.py --reuse
```

## Population and normalization

The five registered shells are 24, 28, 32, 36 and 38. The additional shells 40 and 42 have only four probes each. Read pp. 2–5 of the paper for the exact map, counting gates and definition of a class. Use $t=\lfloor3m/4\rfloor$ and $L=2^{m-t}$. A start has the form $n=x_w+2^t v$ with $0\le x_w<2^t$ and $L\le v<2L$.

At these sizes each nonempty piece for $J=32$ is a single bit. All queries have depth zero. Each class is specified by the absolute entrance time `b` and weight `r`. The original block at time `b` determines eligibility. We test the whole trajectory through time $4m$ even when measuring the first bit. Membership in the sparse population uses the number of survivors in the prefix before imposing the later constraints. Here only complete progressions fail that gate.

Each nonempty refined cell $A$ fixes the earlier word, entrance weight and phase bin. Its ordered pairs have integer weight $L\,2^{-\lceil\log_2 z_A\rceil}$ each. Divide scaled weights by $LN$ to recover the units of the paper. For nonzero absolute gaps both orientations are included. Divide by two for a single orientation. A missing gap has zero weight. Self-pairs occur once. No endpoint deduplication is used.

## Registered scan

The [driver](../src/translated_gaps.py) reads parameters from the earlier sparse-prefix study, using integer threshold comparisons. All the analysis tables contain integers, some too large for floating point.

* [Shells](../data/translated_gaps_shells.csv) include `N` and `B`, the sums `sumY` and `sumZ` of the two endpoints over $S$ modulo $2^{64}$, and counts `good` and `good_high` for $\mathcal G$ and its high subset. The checksums alone use this reduction. Phase bins use exact power-of-two residues.
* [All observed gaps, gzip CSV](../data/translated_gaps_raw.csv.gz) has one row per shell, time, weight and absolute gap `g`. The ordered pair count is `count`, the number of actual next-bit agreements is `same`, and `scaled` is the total pair weight. `support` counts distinct prefixes across all bins, counting any prefix at most once at this key. The C++ scanner compares the actual bits. The Python analysis verifies the rotation sign separately.
* [Classes](../data/translated_gaps_classes.csv), [blocks](../data/translated_gaps_blocks.csv) and [shell summaries](../data/translated_gaps_summary.csv) share the following counts. The two latter tables sum the former, with `classes` the number of nonempty keys. A count of positions, a count of pairs and a dyadically weighted sum are different quantities.

| Columns | Meaning |
|---|---|
| `first`, `best` | The first admissible positive shift and the shift minimizing the phase error within the registered search, with the prescribed fallback. These appear only at class level. |
| `pairs`, `rows`, `sametotal`, `bins` | Ordered pairs including the diagonal, diagonal pairs, next-bit agreements including the diagonal, and number of distinct nonzero absolute gaps. |
| `mass`, `diag`, `off`, `signed` | Full, diagonal and off-diagonal weight, then the signed off-diagonal sum. Add `diag` to `signed` for the original signed energy. |
| `first_overlap`, `best_overlap`, `allowed`, `free` | Numerators of A through D after deleting the diagonal. Divide each sum by pooled `off`. The last two are twice the maximum matched mass. For C, reflecting gaps allows matching on radial distances alone. |
| `first_support`, `best_support` | Off-diagonal weight having a nonempty translated partner, without imposing the partner's capacity. |
| `positive`, `negative`, `retained`, `kept_count` | Positive-sign weight, negative-sign weight, their sum and count of retained absolute gaps after both exact cuts. |
| `surplus`, `deficit` | Positive and negative parts of the signed sum after both cuts, taken per class before summation. For the complete scans `surplus` divided by $LN$ is exactly (27) of the previous paper. |
| `central`, `tail` | Central and outer negative Hall deficits without the diagonal. These are one-sided units. The outer deficit is unchanged by restoring self-pairs. |
| `full_allowed`, `full_defect` | Twice the maximum admissible matching including self-pairs, then total weight less that score. |

## Exploratory measurements

The following tables are outside the five forecasts. The [rank calculations](../src/translated_rank.py) and [residue comparisons](../src/translated_residues.py) use the original gap counts with no simulation or fitted parameters.

| Table | Meaning |
|---|---|
| [Support](../data/translated_gaps_support.csv) | Keep the original length cut. Require support strictly above `cut`, the integer part of $2^{m\,\mathrm{per\_mille}/1000}$. `peak` is the maximum before the support cut and `b,r,g` its first location. `kept` counts retained absolute gap records. `weight` is their mass. `positive,negative` are the two parts of the signed sum taken per class. The row at zero requires support above one. |
| [Windows](../data/translated_gaps_windows.csv) | Apply the triangular kernel at width $2^{-\mathrm{bits}}$. Divide weights by the extra factor `denom`. `positive,negative` are the parts of the signed off-diagonal sum per class. `matched` excludes self-pairs. `energy` restores them. |
| [Ranks](../data/translated_gaps_rank.csv) | `P` intervals and `S` offsets. `slots` counts candidate endpoints times `S`. `edges` counts valid pairs, `rejected` counts existing pairs beyond the phase guard and `shifts` counts distinct shifts used. `budget` is `off` times `S`. `covered` counts the two endpoint weights of each valid edge. `populated` restricts to edges with both weights nonzero. `matched` counts twice their minimum. `signed,positive,negative` use the per-edge signed difference and its two parts. |
| [Allowance](../data/translated_gaps_allowance.csv) | Blocks 0–7 and shell total 8. `positive` takes the positive part of the signed off-diagonal weight per class. Divide `excess1250` and `defect1250` by 1250. The former applies the 0.56% allowance to signed excess, the latter to the whole unmatched weight for rule C. `bad_mass` and `bad_count` are off-diagonal weight and number of classes exceeding the signed allowance. |
| [Residues](../data/translated_gaps_residues.csv) | `P,S,modulus` define the congruence rank comparison of Theorem 11. Divide `covered,populated,matched` by `S` times `off`. Divide `mod_flow,val_flow` by `off` for flexible matching with a common residue or common valuation label. Both compare signed offsets at positive absolute gaps and reflect matches. `projected` and `absolute` are exact fractions given as numerator and denominator, before dividing by `off`. The first sums the signed effects of the valuation means. The other sums their absolute values by label and class. |
| [Extended shells](../data/translated_gaps_extra_shells.csv) and [gap records](../data/translated_gaps_extra_raw.csv) | The same scanner at 40 and 42 with only $2m\le b<2m+4$. All starting values still undergo full eligibility and terminal iteration. |
| [First four positions](../data/translated_gaps_early.csv) | [Common comparison](../src/translated_early.py) on seven sizes restricted to the same four positions. `support_cut` is the integer cutoff, and `peak,b,r,g` give the largest support after the length test. |

## Validation

The checker reconstructs every gap independently at 16 and 19, using the forward additive numerator and a set of earlier residues. It tests folded matching against cuts of the original bipartite graph. For the registered census it compares each time slice with earlier quarter populations and the overlapping first probes with the earlier gap table. It also checks agreement of C with the interval cut formula, all registered ratios, arithmetic margins, triangular inequalities, rank capacities, valuation projections, and the extended shell counts and endpoint checksums. The compressed raw table can be read with Python's `gzip.open(path, "rt")` followed by `csv.DictReader`.
