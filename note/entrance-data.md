# Data for *Which entrances have a past?*

[Paper](../output/pdf/entrance-pasts.pdf) · [Frozen protocol](https://github.com/johnjanik/ATG_Collatz/blob/beeb263eee4d732ea1080a304f66bfb7b0c3e407/note/entrances-preregistration.md) · [Verification](../src/check_entrance_pasts.py)

All paths below are relative to the repository root. Run `make check-entrance-pasts` for the checks, `make reproduce-entrance-pasts` for a full rescan and `make entrance-pasts` to build the PDF. The scans require C++17 with 128-bit integers and Python 3.12. The paper also uses ReportLab and pdfLaTeX. Allow several GiB of RAM for the large shells. The full run writes temporary row and witness files under `build/`. The verification target replays the cyclic cost calculation, which takes about half a GiB. It does not enumerate the two large shells again.

## Common conventions

Write $Q=2^m$, $d=\lfloor0.69m\rfloor$, $t=2m-d$, $u=W_t$ and $v=W_{2m}$. The map is the shortcut map. One step divides by two after the optional odd operation. A row has entrance $X=T^t(n)$, middle integer $Y=T^{2m}(n)$ and terminal integer $Z=T^{4m}(n)$. A continuation letter contains consecutive parities beginning at $Y$, with the earlier bit first.

The primary count requires four distinct $X$ in one stratum, a common suffix of length $d$ within each side, different $Z$ across the sides, and a common selection of $b=\lceil m/20\rceil$ identical letters across all four rows. A **ticket** is an ordered quadruple with a choice of selection. If there are $c$ positions with four equal letters, one unordered pair of unordered sides gives $8\binom cb$ tickets. All strata use exact integer comparisons. The raw counts pool tickets with these multiplicities. They are not counts of independent draws.

## Registered minimum weight

These tables take $12\le m\le23$ and the least $u$ with $3^u\ge2^t$. The primary pool uses $18\le m\le23$.

* [entrance_depths.csv](../data/entrance_depths.csv) has one row per $(m,t,u,v,h)$. Depth $h=0$ is the ambient population after the real interval and future tests. For $1\le h\le u$, at least one path must undo $h$ odd steps with the count and survival tests at every reverse cut. Depth $u+1$ adds the initial shell condition. `entrances` counts distinct $X$. `sides` counts ordered pairs with common suffix and equal selected letters, summed over selections. `tickets` is the primary count. `blocked` counts ordered combinations formed from two different unordered sides with common selected letters that have a terminal in common. These include shared entrances. `histogram` adds a common letter histogram to `tickets`. `full` also requires the four equal cross tables. `tables` requires the equal cross tables directly on `tickets`. Taking margins forces matching histograms within each side. The preregistration overstated this implication across sides. Both readings give zero in this census.
* `starts`, `outside`, `multiple` and `max_mult` are diagnostics for the entire stratum repeated at each $h$. They count in-shell starts, complete inverse paths starting outside the shell, entrances with more than one in-shell start, and the largest in-shell multiplicity.
* [entrance_forecasts.csv](../data/entrance_forecasts.csv) sums over $v$. The row $m=0$ is the registered pool. `ambient`, `halfway` and `genuine` are counts of entrances at $0,\lfloor u/2\rfloor,u+1$. A suffix `_R` gives the corresponding ticket count. `histogram` and `full` are the ambient counts. The two forecasts sum rational fixed-size expectations within strata, rounded to 12 significant digits for display.
* [entrance_live.csv](../data/entrance_live.csv) lists the 21 genuine pairs of sides in the pool, including all ticket multiplicities. The first two entrances form one side and the last two the other.

## Exploratory analyses

* [entrance_simulation.csv](../data/entrance_simulation.csv) gives the frequency distribution of simulated pooled ticket totals. Each model has 10,000 draws. In each stratum the sample is uniform without replacement at the genuine size, from the ambient or halfway population. Python's `random.Random(6309297)` is shared across strata and models in the order specified by [the script](../src/entrance_pasts.py).
* [entrance_remaining.csv](../data/entrance_remaining.csv) pools the same strata at $h=u-\text{missing}$. `observed` always refers to final genuine tickets and `predicted` recalibrates using the indicated earlier cut.
* [entrance_last.csv](../data/entrance_last.csv) saves each candidate at $h=u-1$. `first` and `second` are parity bit masks, with the earliest letter at bit zero. Bit $r$ of `trits` is set if a valid reverse path reaches time one with $2y-1\equiv r\bmod3$. [entrance_trits.csv](../data/entrance_trits.csv) counts each of the seven nonempty masks by stratum. [entrance_phases.csv](../data/entrance_phases.csv) gives the number of tickets admitting each ordered assignment of four residues. A ticket may admit several assignments.
* [entrance_higher.csv](../data/entrance_higher.csv) covers every higher $u$ with $0\le s_t\le0.293m$ for $12\le m\le18$. The conventions for `h`, `entrances`, `histogram` and `full` are unchanged. Among all full-table tickets at depth zero, `k0` through `k4` count those with exactly that many individual rows still present at depth $h$. Their sum is constant within a stratum and `k4` equals `full`. [entrance_higher_witnesses.csv](../data/entrance_higher_witnesses.csv) records all 19 ambient pairs of sides. The verifier runs their actual continuations, forms the four 16-entry tables directly, reconstructs all their reverse depths, and regenerates the two sets of possible sides from each of the four middle configurations.

## Two new shells

[entrance_shell_sides.csv](../data/entrance_shell_sides.csv) saves every unordered pair of genuine starts in $H$ with the same $v$, histogram and suffix. These scans at $m=37,38$ include all $u$. The two sides of a rectangle may have different entrance weights.

[entrance_shells.csv](../data/entrance_shells.csv) includes $N=|S|$, $|H|$ and the number of unordered sides for each shell. `starts` counts by distinct starts. `two`, `three` and `four` partition that count by the number of distinct $X$. `support` keeps only the sides with different $X$ and deduplicates the entrance pairs within each label. `live` and `grids` count ordered quadruples with some passing selection before and after full table equality. The other four fields count tickets, successively requiring the common selection, equal table traces, equal first-bit match counts, and equal tables. [entrance_witnesses.csv](../data/entrance_witnesses.csv) lists all full-table pairs of sides by starts with their $X$, $Z$ and number of common letters.

## Finite calculations behind the theorems

[entrance_mergers.csv](../data/entrance_mergers.csv) records first equal-state, equal-weight mergers at gap four among surviving addresses. `addresses` counts them at their first depth only. `least` is the least smaller start at that depth, or zero for an empty level. `visited` counts visited search nodes at horizon 50, including nodes discarded by the bound. The checker compares horizons 34, 42 and 50. Their pruning counts may differ.

[entrance_plateau.csv](../data/entrance_plateau.csv) tabulates the maximum over units of the minimum number of inverse even steps needed to undo $h$ odd steps. `closed` requires the resulting state to be a unit when set. The initial height allowance is `relaxed` times $\log_2(3)-1$. The modulus is $3^{h+\text{closed}}$. `attainers` counts residues attaining `max_even` and `least` is the least such residue. The recursion tracks the height floor and remaining ternary precision. It checks all budgets through $4h+2$, failing if any unit is still unresolved.

[entrance_cycle.csv](../data/entrance_cycle.csv) uses a second algorithm in reverse doubling order. With `closed=1` and `relaxed=h` the survival floor is inactive. The two algorithms agree through 14. The cyclic computation goes to 17 and checks the minimum recurrence again at every unit.
