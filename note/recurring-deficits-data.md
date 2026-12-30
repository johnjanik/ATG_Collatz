# Recurring multiplicity deficits

[Research note](../output/pdf/recurring-deficits.pdf) · [First registration](recurring-deficits-preregistration.md) · [Prospective validation](recurring-deficits-validation.md) · [Arithmetic scanner](../src/recurring_deficits.cpp) · [Independent checks](../src/check_recurring_deficits.py)

## Running the study

Use GNU Make, C++17 with unsigned 128-bit integers and OpenMP, and Python 3.10 or newer with the repository dependencies. ReportLab and pdfLaTeX build the paper. Run from the repository root.

~~~sh
make check-recurring-deficits
make reproduce-recurring-deficits
make recurring-deficits
~~~

The first command verifies the saved tables, performs direct integer checks at 16, 20, 24 and 60 and tests the window and residue identities. The second repeats the scans and checks, using up to two scanner workers. It took about four minutes for the scans on this machine. The last command builds the paper. To regenerate the derived tables without rescanning, run the following.

~~~sh
python3 src/deficit_tests.py
python3 src/deficit_explore.py
python3 src/deficit_credits.py
python3 src/deficit_certificates.py
python3 src/deficit_validate.py --rescore
python3 src/deficit_windows.py
python3 src/deficit_returns.py
~~~

## Design and chronology

[3042e14](https://github.com/johnjanik/ATG_Collatz/commit/3042e141e4547f9faa05c472497b5507e7a43537) froze the first five forecasts before new measurements. The two original folds use shells 44, 48, 52, 56 and 60. All passing lists use exactly the tested entrance class on pp. 4–5. In particular, this is **one class per shell**, not a sample of all the classes. A support certificate by itself does not validate a gap-weight ratio.

The analysis of flow, opportunity counts, compensating weights and the first population bounds was exploratory. The original raw counts were scanned twice. The scan with flow diagnostics reproduced the original two kinds of records byte for byte. The validation design and its code were then frozen in [1e9ee5e](https://github.com/johnjanik/ATG_Collatz/commit/1e9ee5e05d908ce039de542e54a3d72127b40560). Four new batches at 60, folds 2 through 5, were drawn afterward. Only these fresh draws enter the three validation outcomes and the simultaneous population bounds in the paper. There was no optional stopping. The two more detailed one-history studies are exploratory.

[The sampler](../src/deficit_sample.py) uses 65,536 draws per fold, with replacement from the earlier parity words that clear the height barrier through $t=3m/4$. The number of such words is $R$. For each rank, enumerate all $L=2^{m-t}$ lifts and test the actual trajectories. Random ranks come from Python `random.Random(75030000 + 10*m + fold).randrange(R)`, repeating the call on the same generator. Support counts presence per draw. Repeated draws of a prefix are retained. Shell sizes and observations are different quantities. The independent-draw model describes the statistical guarantee. Pseudorandom execution is deterministic at the recorded seeds.

## Primary measurements

* [Initial samples](../data/recurring_deficits_sample.csv) and [validation samples](../data/recurring_deficits_validation_sample.csv) record the entrance weight `r`, population `R`, sample size, `n` and `high` votes surviving the first half and reaching the high threshold respectively, and checksums `sumY` and `sumZ` modulo $2^{64}$ on all $S$ votes. The terminal test uses the full iterate. The remaining columns concern the chosen entrance class. `root` counts its $S$ votes. `good` counts the votes also in $\mathcal G$ and `odd` counts their odd votes. `occupied` counts occupied cells. `diag` and `off` are scaled pair weights. `off2` adds the squares of whole-draw off-diagonal weights.
* [Initial gaps](../data/recurring_deficits_gap.csv) and [validation gaps](../data/recurring_deficits_validation_gap.csv) omit zero observations. Each absolute gap includes both orientations. `count` counts ordered incidences and `same` counts those with actual equal bits. `scaled` adds $L 2^{-\lceil\log_2 z_A\rceil}$ per incidence. `squared` sums squares of the total scaled weight of a gap within each draw, including all the bins in that draw before squaring. `support` counts the draws with at least one such pair. To recover a draw's $Y_g$ in Lemma 2 divide its scaled total by $L$. For the plug-in estimate of $f(g)$ divide the sum by $L$ times the number of $S$ votes in the sample.
* [Initial flows](../data/recurring_deficits_flow.csv) and [validation flows](../data/recurring_deficits_validation_flow.csv) use one row per nonempty state $(u,i,a)$ of Proposition 11. `even` and `odd` are current votes on all $S$ starts. The `good_` columns apply the complete $\mathcal G$ gate. No entrance-weight filter is applied to these tables. [The balance table](../data/recurring_deficits_balance.csv) is exploratory and uses folds 0 and 1. `good` selects the population. Divide `base` by `unit` for the reference tail. Divide `pos`, `neg` and `time_pos` by `unit` times `total` for the respective corrections. The last takes the positive part after summing each time slice. The checks also reconstruct the flow on validation samples.

## Derived quantities

* [Tests](../data/recurring_deficits_tests.csv) contain the plug-in support minimum `min_draws`, the stricter minimum `lower_min`, counts above them after the length test, and the eligible and deficit sets `F` and `H`. `_w` denotes scaled weight. `base` precedes the completeness test. `rev_` uses negative ranks ending at the positive rank. `both` and the following columns use the common available domain. `signed` is the actual signed off-diagonal weight. [The frozen scorer](../src/deficit_tests.py) implements the five comparisons.
* [Replication](../data/recurring_deficits_replication.csv), [events](../data/recurring_deficits_events.csv) and [shifts](../data/recurring_deficits_shifts.csv) use the original batch-0 selection. `stable_w` credits the batch-0 weight only when the batch-1 ratio at the same arithmetic ranks passes. `full_both` additionally requires reselection. `partners` gives every negative rank, separated by spaces. `common` counts the individually deficient shifts passing in both folds. `gaps` in the shift table counts distinct such gaps.
* [Credits](../data/recurring_deficits_credits.csv) implement Proposition 1. Divide `missed`, `debit`, `other`, `credit`, `unused` and `net` by `unit` for $I,D,O,C,V,E^\circ$ in scaled units. `M` and `H` are already in those units.
* [Exposure](../data/recurring_deficits_exposure.csv) uses direct counts of lift pairs satisfying bin agreement modulo four. `usable` requires nonzero opportunity counts throughout the original list. `exposure_H` applies the ratio test to opportunities alone. `explained` is the intersection with the raw test and `agree` includes joint rejections. `adjusted` uses the weight per opportunity. The `stable` fields repeat the corresponding tests in the other fold. All these are weights in the selection fold. The final four fields identify one shift and count its original common edges, those predicted by opportunity alone, and those still passing after adjustment.
* [Initial bounds](../data/recurring_deficits_bounds.csv) and [initial certificates](../data/recurring_deficits_certificates.csv) are exploratory. [Validation bounds](../data/recurring_deficits_validation_bounds.csv) and [validation certificates](../data/recurring_deficits_validation_certificates.csv) use the new draws. The `num` and `den` pairs store exact rational values. `n_mass_lower` is the sum of $L_g$ in the paper. `off` and `voters` are $U_O$ and $U_V$. `share_ppm` rounds the lower bound on the class share down in parts per million. `U_ppb` rounds the lower bound on the contribution to Equation (30) down in parts per billion of $N$. `edges` lists passing shifts and `also_adjusted` gives the subset also certified per opportunity. The `adjusted` flag in each certificate tests the full adjusted list mean separately. The [population test](../src/deficit_certificates.py) uses rational comparisons throughout.
* [Windows](../data/recurring_deficits_windows.csv) use one high integer at 60. The previous bins and bits constrain the lifts. `grid` gives the denominator of the endpoint grid and `width` gives the longest allowed elementary interval in those units. `positive` and `negative` count candidate arcs. `active_plus` and `active_minus` require nonzero opportunity. `pairs` counts unordered opportunities. These counts precede any partner survival test.
* [Returns](../data/recurring_deficits_returns.csv) record the number of missed positive arcs in 14 further steps among all initially positive gaps for that same integer. [Shift path](../data/recurring_deficits_shift_path.csv) measures distance from a half turn at shift +9720 in all 120 one-bit frequencies. `hit` uses the finite $1/16$ guard. Neither table measures the population in Equation (35).

The data do not give a complete shell census, an effective threshold for the asymptotic estimates, or an estimate of the decay exponent.
