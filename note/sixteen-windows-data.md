# Recurrence across sixteen windows

[Paper](../output/pdf/sixteen-windows.pdf) · [Preregistration at 191928a](https://github.com/johnjanik/ATG_Collatz/blob/191928a2f36b105356932cddf6c1c88ba4145229/note/sixteen-windows-preregistration.md) · [Data](../data/sixteen-windows/) · [Earlier study](partner-coverage-data.md)

## What the experiment measures

For each of $m=72,76,80$ take $t=3m/4$, $L=2^{m-t}$ and $n=2m$. Enumerate all $L$ lifts of each of two parity prefixes. Prefix 0 has zeros only at positions $(t-6,t-5)$ and prefix 1 only at $(t-8,t-7)$, indexed from zero. Retain $S$ with $W_n=t-2+\lfloor(n-t)/2\rfloor$. The six scans cover 3,670,016 lifts with 295,979 retained. Every original start has its own vote. Follow exact shortcut Collatz iterates through 1.

The 24 two-query windows begin at continuation times $\lfloor nj/24\rfloor$ for $0\le j<24$. Reset the earlier mark count at each entrance. A hit requires graph marks at both queries and enough partners of the given type at the second. The [enumerator](../src/sixteen_windows.cpp) uses all voters at each needed state and observed support on one or more prefixes. It checks that truncating phase products cannot change any bin or matching decision. As in [the matching design](ten-histories-preregistration.md), zero-mass candidates remain in the matching. The actual height and high classifications are used for reporting only.

These are local tests. At these lengths the original windows have at most one query. We omit automatic marks, the full support threshold, the depth and size-ratio requirements, multiple transitions in each window and the joint extension tests. The finite test does not measure the asymptotic obstruction on page 24.

## Reproduce from the repository root

Use Python 3.10 or later with assertions enabled. The checks and audit need only the standard library. The scan uses C++17 with 64-bit unsigned long, unsigned 128-bit arithmetic, GMP and its C++ headers. Keep C++ assertions enabled. The paper uses ReportLab with Vera fonts and pdfLaTeX with the packages listed in the [source](sixteen-windows.tex).

| Command | Result |
|---|---|
| `make check-sixteen-windows` | [Check](../src/check_sixteen_windows.py) the saved trajectories, masks, distributions, forecasts and numerical margins of the proofs. |
| `make audit-sixteen-windows` | [Independently enumerate](../src/audit_sixteen_windows.py) every lift using Python integers. Rebuild the largest evaluated entrance state of the last window at each length and all its relevant second states using full phase numerators. |
| `make reproduce-sixteen-windows` | Run the C++ scan and both summary calculations in `build/sixteen-windows`. Compare all 12 CSVs byte for byte, then run the checks and audit. Allow several minutes. |
| `make compare-sixteen-windows` | Repeat the comparisons on regenerated outputs. |
| `make sixteen-windows` | Build the [figures](../src/plot_sixteen_windows.py) and paper from saved results. |

## Row-level files

Each of [72](../data/sixteen-windows/72/), [76](../data/sixteen-windows/76/) and [80](../data/sixteen-windows/80/) has three files. Read the integer fields without floating-point conversion.

* `population.csv` has one row per prefix. `r` is $W_n$, `k` the high cutoff on $a_n$, `cut` the minimum cell size and `endmin` the minimum total $W_{2n}$ for the terminal height test. `xw` gives the residue for reconstructing $x=x_w+2^t v$. `rows,high,sumY,sumZ` count retained and high starts and sum the two exact endpoints over all retained starts.
* `profiles.csv` identifies each start by `prefix,v`. `a` is $a_n$ and `height` requires both inequalities of Equation (2). The remaining fields are 24-bit masks with window zero at the least significant bit. `active` requires activity at both queries, `both` records two ungated marks, and `majority` requires those marks and both strict odd majorities above 55%. `h0` through `h3` mark hits by type at fraction $10^{-5}$, and `t0` through `t3` use $1/100$. Intersect a hit mask with `active` for the activity test, and additionally with `majority` for the full pair of gates.
* `states.csv` records each evaluated second state, indexed by window `j`, entrance time `i`, entrance weight `a`, first bit `b` and first bin `q`. It requires the earlier mark and at least one cell meeting `cut`. For each query `z,odd,mass,groups` give voters, odd votes, total ordered weight scaled by $L$, and complete groups. First-state totals repeat. `marked` counts second marks, `edges0` through `edges3` count surviving directed edges by type and `other` counts the remaining edges.

## Summary files

The [distribution](../data/sixteen-windows/distribution.csv) separates all, high and height-qualified starts. `threshold` is the reciprocal of the partner fraction. `w0` through `w23` count hits by window, `n0` through `n24` count starts by exact hit count, and `tail` counts starts with at least 16. `pairs` counts unordered hit-window pairs within starts. The independent reference for the mean is `reference_numerator` divided by `rows` squared. `independent_tail_rows` uses the 24 marginal rates. [Forecasts](../data/sixteen-windows/forecasts.csv) use integer comparisons in the [summary code](../src/sixteen_summary.py). The sixth prediction failed.

The [exploratory control](../data/sixteen-windows/control.csv) at 80 preserves the activity mask of each start. Each model adds the indicated grouping variable to the previous ones. The [calculation](../src/sixteen_control.py) bounds the expected number reaching 16 under independent permutations within groups at each window by `lo/scale` and `hi/scale`. `eligible` counts starts active at 16 or more windows. The final model uses the first bit retrospectively. These comparisons give no independence theorem for the genuine histories.
