# Preregistration for synchronized earlier cuts

Frozen on top of 79ab63b0de06880d2eb15396c41d88a35b4ddc5d before computing the new intersections, forecasts and completion counts. The earlier paper reports 224 genuine primary tickets, empty full-table strata at minimum weight, the reverse support plateau and the totals by distinct entrances at 37 and 38. Those are background. The new question is how often four rows can use one label at two earlier cuts with a single consistent past for each row.

## Fixed finite experiment

Use the exact ambient rows of *Which entrances have a past?*, pp. 2–4, with the minimum entrance weight u and every m from 18 through 23. Keep the full integer X, the exact terminal Z and the same strata (m,v). Use that paper's primary tickets. They have four distinct entrances, a common suffix within each side, four unequal cross ends, and a single selection of ceil(m/20) paired continuation letters on which all rows agree. Count all orderings and all selections. Keep the zero shells. The available full-table test has an empty denominator, so this is a necessary screen.

Set c = floor(t/2) and a = floor(t/4). Starting at X with weight u, enumerate actual integer inverse branches back to a. At every cut i require 0 <= W_i <= i and 3^W_i >= 2^i. Require the states at c and a to be prime to three, which is necessary for an earlier odd step. Omit tests before a. Call the rows with some such path D. No root-shell test is added at a.

For modulus M in {1,2,3,6,36} attach to a row the SET of label pairs

    ((W_c, X_c mod M), (W_a, X_a mod M))

from these paths. Count at most once per row and label pair even if several paths realize it. The comparison set is the Cartesian product of the two projections of this same set, allowing spurious combinations. Both use the same D. For each label pair L count the primary tickets on its rows and sum over L. Denote the coherent sum by J_M, the product comparison by P_M. The unit of counting is a ticket WITH a common label pair. Neither is a probability of the union over labels. R(D) counts each ticket without the label. Pool by summing raw counts before taking ratios.

The permutation forecast for J_M in each stratum is R(D) times the sum over coherent labels of (n_L)_4/(|D|)_4, with falling factorials and n_L the number of distinct rows bearing L. Use zero for fewer than four rows. This shuffles entire sets of labels among the rows of D. No independence is assumed among tickets.

## Predictions

1. With both cuts synchronized modulo six, J_6/R(D) is positive and less than 1/1000 in the pool.
2. The common path matters. Predict J_6/P_6 < 0.9 pooled. A zero denominator is inconclusive.
3. Conditional on D, forecast J_6 within a factor two of the pooled permutation prediction. Zero prediction and zero observations are inconclusive. Exactly one zero is a miss.
4. For a fixed stratum, coherent label pair, selection and selected list, fix the two suffixes too. Repeatedly remove ordered tickets with fewer than two remaining choices for any single row after fixing the other three. Count the surviving tickets with their labels. Predict positive survival at M=1 and zero survival at M=36 in the pool. Report M=6 too. The threshold two probes the first nontrivial deletion. It is not an evaluation of the asymptotic exponent at these lengths.
5. In the independent genuine census at m=37 and 38, use the previously published common (v,histogram) sides. Retain four distinct entrances counted by ordered starts with a common u, selections and unequal cross ends. Predict that synchronization of both (weight,state mod 6) cuts leaves less than 1 percent of the pre-synchronization tickets pooled. Report per-shell counts. A zero pooled denominator is inconclusive.

## Scope and checks

The finite cuts and moduli are proxies for the growing synchronization schedule. At these lengths the full starting modulus alone would identify a start. Do not infer exponential decay from finite zeros or a calibrated forecast. Verify entries against forward or independent residue calculations, confirm the old shell totals and check deletion against explicit quadruples. Any further diagnostics, cut choices, proof consequences and larger tests are exploratory. Report failures, empty populations, and deviations. No outcome-based stopping.
