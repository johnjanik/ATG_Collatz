# Partner-list coverage data and checks

[Paper](../output/pdf/partner-coverage.pdf) · [Preregistration at 8856c61](https://github.com/johnjanik/ATG_Collatz/blob/8856c61aa6b49c25cb992acab1e7f2dd263d2453/note/partner-coverage-preregistration.md) · [Data](../data/partner-coverage/) · [Previous data guide](ten-histories-data.md)

## Interpretation

The asymptotic calculation uses the original graph on $S$. The finite study uses two prefixes per run, one initial weight and three consecutive queries in one enlarged window. The fresh runs examine 58,720,256 lifts at $m=88,92,96$. The reference uses the two previously studied prefixes at 96. Each run has its own arithmetic weights. All actual starts keep their multiplicity, including after a merger.

The local rule uses support on one observed prefix, omits the majority and activity gates and does no graph deletion. None of the fresh states clears the 55% majority gate. The experiment also omits the large family tests of the asymptotic paper. The numbers measure the local tests only. They cannot be extrapolated to the distribution of the four populations on the full graph.

[Five of six forecasts held](../data/partner-coverage/forecasts.csv). Forecast 5 failed for persistent partners at 96. Of 6,818 anchors, 1,480 reached coverage 3/4. All were low on the first prefix. The subsequent deletion experiment is exploratory. See [pages 6–8](../output/pdf/partner-coverage.pdf#page=6).

## Build and check

Use the repository root. The saved-table checks need Python 3.10 or later and its standard library. Keep assertions enabled in Python and C++. For regeneration use GNU Make, a C++17 compiler supporting 64-bit unsigned long and unsigned 128-bit arithmetic, and GMP with the C++ headers. The paper uses pdfLaTeX, the packages listed in [the source](partner-coverage.tex), and ReportLab with its Vera fonts.

| Command | What it does |
|---|---|
| `make check-partner-coverage` | Verify numerical inequalities with rational bounds, recompute saved paths and height floors, check list identities, reference counts and deletion rounds, and recalculate the distribution and forecasts. |
| `make reproduce-partner-coverage` | Enumerate the four runs into `build/partner-coverage`, generate tables, compare every released CSV byte for byte and run both the audit and the saved-table checks. Allow tens of minutes and about 1.5 GB of scratch space. |
| `make compare-partner-coverage` | Repeat just the comparisons after regeneration. |
| `make audit-partner-coverage` | Repeat the separate packing calculation using the raw gap codes after regeneration. |
| `make partner-coverage` | Build the plot and paper from the saved data. No full scan is needed. |
| `make check-ten-histories` | Run the previous paper's checks, including the earlier witness. |

The enumeration uses [the existing scan](../src/ten_histories.cpp) extended to the three fresh runs. When the optional final argument is `coverage`, the two prefixes at 96 have zeros at $(t-6,t-5)$ and $(t-8,t-7)$. The default pair has zeros at $(t-2,t-1)$ and $(t-4,t-3)$. The integer comparison rules, matching blocks and gap codes are those of the [previous design](ten-histories-preregistration.md). The current fixed widths and block sizes are specific to the stated lengths.

## Saved tables

[88](../data/partner-coverage/88/), [92](../data/partner-coverage/92/) and [96](../data/partner-coverage/96/) each contain the five scan tables `ten_populations`, `ten_states`, `ten_cells`, `ten_gap_weights` and `ten_paths` as CSV files. Their columns and gap codes are defined in the [previous guide](ten-histories-data.md). The [reference](../data/partner-coverage/reference/) reuses the original [96 inputs](../data/ten96/). Use arbitrary precision for the integer endpoints.

Each run has a `coverage.csv`. Use `(prefix,v)` to find the anchor in the path table. Each anchor has seven rows.

| Field | Meaning |
|---|---|
| `m,prefix,v,a` | Shell, zero-based prefix index within the run, lift index and continuation weight $W_{4m}-W_{2m}$. |
| `high,live` | Whether $a\ge k$ and whether the height floor $s_j\ge-0.74m$ holds through $4m$, respectively. The latter condition applies to all selected anchors. It never filters the original partner lists. |
| `type` | 0 for passing at both ends of a transition. For 1, 2 and 3 the gap first fails the corresponding comparison at the earlier query and passes at the later one. |
| `matched` | Use 1 for the registered test. For the second transition of type 1, 2 or 3 it requires membership in a complete matching group at query 0. The extra rows with 0 omit this condition to reproduce the previous design. |
| `first,second,repeat,lists` | Sizes of the two partner sets, their intersection size and the product of their sizes. Repetitions count in the denominator. Only distinct partners can succeed. |
| `two,five,ten` | Ordered lists extendible to the specified number of distinct anchors including this one, all of this prefix and weight, with the floor and pairwise terminal spacing. |
| `raw` | The size-ten count with only terminal spacing removed. |

[Summary](../data/partner-coverage/summary.csv) groups those rows by run, part of the population, type, matching rule and coverage level. `anchors` includes all anchors. `undefined` counts anchors with empty lists, excluded from the means and distribution. `pooled` is total successes over total lists. `mean` weights eligible anchors equally. `median,p90,max` use nearest ranks with the lower middle observation at even sizes. The seven count columns give masses at zero, $(0,0.01)$, $[0.01,0.10)$, $[0.10,0.50)$, $[0.50,0.75)$, $[0.75,1)$ and exactly one. [The summary code](../src/partner_summary.py) uses integer comparisons for the forecast decisions.

[Deletion rounds](../data/partner-coverage/peeling.csv) start with exact 75% passers in the fresh 96 type 0 rows. At each later iteration [the algorithm](../src/partner_peel.py) keeps the original partners and denominator but requires ten still-present anchors. It drops spacing, so `covered_upper` is an upper bound on successes with spacing. `keep` means $4\cdot\text{covered_upper}\ge3\cdot\text{lists}$. The two rounds take 1,480 to 403 to zero. The empty result also rules out a stable subset with the original spacing.

## Independent calculations and scope

[The main census](../src/partner_coverage.cpp) intersects sets of anchors for partner pairs. For each list it solves the terminal packing problem separately through each incident anchor. The exact minimum distance is the least integer $D$ with $D^{20000}\ge 2^{10621m}$. [The audit](../src/audit_partner_coverage.py) selects one floor-passing anchor per run, prefix and type, maximizing in order `raw-ten`, `ten`, `lists` and then minimizing `v`. For each of these 32 targets it fixes the first partner and propagates sets of second partners through the ordered terminal integers. This changes both the direction of intersection and the packing algorithm. It shares the integer paths and raw gap codes with the main census.

[The saved-data checker](../src/check_partner_coverage.py) iterates every one of the 86,381 saved paths across the four runs, checks the height conditions on 13,686 anchors and verifies the arithmetic of all 95,802 coverage rows. It compares every old high-anchor row with [the earlier census](../data/ten96/ten_coverage.csv). It also checks the numerical margins in the proofs. The analytic arguments, including the asymptotic discrepancy input, are given in the paper.
