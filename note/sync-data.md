# Two earlier cuts · Data and reproduction

[Paper](../output/pdf/sync-pasts.pdf) · [Frozen plan](https://github.com/johnjanik/ATG_Collatz/blob/45a128fd9db9804d53159f2b42aac42b7e7fc6bb/note/sync-pasts-preregistration.md) · [Earlier census](entrance-data.md)

The first three tables implement the preregistered study. The last two are exploratory. Each row of every table is an exact count except for the two decimal display fields in the forecast table. All counts use integer or rational arithmetic. No random seed is needed.

## Reproduction

Use Python 3.12, a C++17 compiler supporting unsigned 128-bit integers, ReportLab and pdfLaTeX with the packages used by the preceding papers. Run the following commands in the repository root.

```sh
make reproduce-sync-pasts
make sync-pasts
```

The first target rebuilds the ambient archive, runs the scans, writes the five CSVs and performs the independent checks. Run `make check-sync-pasts` for just the checks. The forward reconstruction of every selection is the slowest step and can take tens of minutes. The second target builds the figures and paper. The [saved genuine sides](../data/entrance_shell_sides.csv) come from [the preceding census](../src/entrance_shells.py). To recreate those sides from the shell scans as well, run `make reproduce-entrance-pasts` first.

## Registered tables

### [Counts](../data/sync_counts.csv)

Every stratum has 13 rows. The columns `m,v` fix the shell and the odd count at time $2m$. The entrance count $u$ is the least integer with $3^u\ge 2^t$. The search retains the exact terminal integers. At every reverse time from $t$ through $a$ it checks survival, the remaining odd budget and being a unit at three. A nonunit at an intervening time cannot go back to a unit at $a$.

* `M` is the test modulus. The special value 0 with `kind=D` gives one unlabelled population of all entrances admitting a path in that stratum.
* `joint` gives each entrance its set of actually attained label pairs. `product` takes the Cartesian product of the projections of the same set. At modulus six, `a` and `c` use just the indicated projection. Modulus one retains the earlier weights.
* `labels` counts nonempty label sets of rows, `incidences` sums their sizes, `largest_label` is the maximum size and `falling` sums the fourth falling factorials of their sizes. Repeated paths to the same label count only once per entrance.
* `tickets` sums ordered quadruple and selection combinations over common labels. A combination may be counted for more than one label. `live_labels` counts labels admitting a ticket before deletion.
* `max_group` is the largest selected group visited by the side counter. It ignores labels with fewer than four rows and suffixes with only one row before selection. Groups of size one after selection can be visited.
* `core` counts surviving ordered combinations after iterated deletion at threshold two, holding the label, selection, selected list and both suffixes fixed. `biggest_core` is the maximum for a single ordered pair of such groups.

The [scanner](../src/sync_pasts.cpp) views each unordered side as an edge between terminal values, allowing loops and repeated edges. For a new side, subtract the number of prior sides touching either endpoint, correcting once for an intersection at two different endpoints. Each disjoint pair of edges gives eight orderings. A within-side equality is allowed. When ends do not interfere, the deletion count follows from group sizes. Otherwise the program enumerates quadruples and updates all four degrees to stability.

### [Forecasts](../data/sync_forecasts.csv)

[The driver](../src/sync_pasts.py) aggregates by shell and gives a pool with `m=0`. Sizes and totals are summed across strata, maxima taken across strata. For each stratum the forecast multiplies its unlabelled count by the ratio of the corresponding `falling` column to the unlabelled one. Forecasts are added before division. `forecast_num` and `forecast_den` give the exact fraction. `forecast` and `ratio` give the decimal prediction and the observed count divided by it. A zero forecast has blank ratio. The main registered comparisons use `joint` at modulus six.

### [Genuine histories](../data/sync_genuine.csv)

Start with the published common-suffix sides at 37 and 38 sharing the same middle weight and overall continuation histogram. Count by ordered starts and selections. Require four distinct entrances and unequal cross ends. A row with `u=0` is a shell total. `all_u` is populated only there and allows the two sides to have different entrance weights. All remaining columns require a common entrance weight. `common_u` has no additional tests, `a6,c6` require weight and residue at just one cut and `M1,M2,M3,M6,M36` require both cuts at the stated modulus. Dividing by the shell or pooled `common_u` count implements prediction 5.

### Independent checks

[The checker](../src/check_sync_pasts.py) generates binary segment inputs, computes their forward weights and offsets, then uses integer lifts to recover every path. It checks the multiset of path labels against the fresh trace, calculates tickets by distributing each unordered side over all selections it supports, and replays the permutation forecasts as fractions. It verifies deletion by explicit ordered tuples in every coherent modulus-six and modulus-36 cell and in every mode at 19. The check at 37 and 38 rebuilds the individual parity strings, their selected positions and earlier integer states directly. The archive and raw trace are reproducible scratch files under `build/`.

## Exploratory tables

### [Ternary depths](../data/sync_depths.csv)

Each [side](../data/entrance_shell_sides.csv) enters once. `merged=1` indicates a common entrance. `pairs` counts all sides and `weights` restricts to common weights at both earlier cuts. `disjoint` also checks the interval separation of Corollary 5. Subsequent counts refer to that population. Columns `a_only,c_only,saturated` use the individual or joint depths of Equation (14). Columns `j1` through `j8` use equal trit depths at both cuts. The [calculation](../src/sync_depths.py) uses the states and the [check](../src/check_sync_depths.py) instead computes the affine numerators and exact orders of differences.

### [Distances on earlier windows](../data/sync_windows.csv)

Use the 2,919 distinct-entrance sides with both earlier weights in common. Each row is a joint histogram bin. `one` is the minimum parity distance on one sufficient interval under Equation (20), `up_to_two` is the minimum on one or two disjoint intervals, and `pairs` counts unordered sides in the bin. These are pair diagnostics without a selection or the other two rows. The [scan](../src/sync_windows.py) compares integer ceilings at the two ends and the [independent program](../src/check_sync_windows.py) maximizes the covered length at each mismatch budget using exact comparisons of powers.
