# Preregistration for the four-entrance experiment

Frozen against b406e106372a17b2a329042b8c301db49e7c009e before computing the new tables. The repository already gives the genuine reduced-label full-table zeros through m = 36. Those are background, not predictions. No counts of the proposed ambient entrance population or its overlap with genuine earlier orbits were used to choose the following tests.

## Population and estimands

Use the notation and the map of *Four histories at the same selection*. Take every m from 12 through 23, Q = 2^m, L = 2m, d = floor(0.69m), t = L - d, u = ceil(t/log2(3)). This fixes the lowest surviving weight at the entrance. For the ambient set take **every** integer X in the closed interval

    (3^u / 2^t) [Q, 2Q - 1 + u/3].

Starting from X with accumulated weight u at time t, require all remaining survival, upper weight, continuation weight and floor tests of H through time 4m. Retain the actual terminal integer. Stratify by v = W_L. Let A be this set in each stratum, G the subset reached by at least one surviving n in [Q,2Q) with W_t = u. Count distinct X, with earlier multiplicities a separate diagnostic.

The primary count R counts ordered quadruples of distinct entrances in a stratum. Require the same d-bit past suffix on each side, unequal terminal integers across every cross pair, and one common selection of b = ceil(m/20) continuation letters on all four rows. Count once per passing b-subset of positions. Pool all b-subsets without resampling. This deliberately drops the histogram, joint table and fine labels to get a measurable necessary screen. Also report the stricter one-window version requiring equality of the complete joint tables on all four cross pairs, which forces equal histograms. Keep zero counts. Neither screen requires the asymptotic table band or the quadratic exclusions.

## Frozen hypotheses

1. **Scarcity.** On pooling the raw tickets for m = 18 through 23, R(G)/R(A) is below 10^(-6). The fourth power of small individual occupation probabilities motivates this threshold.
2. **Calibration.** Within each (m,v) the prediction is R(A) (|G|)_4 / (|A|)_4 under uniform fixed-size occupation, where (x)_4 is a falling factorial. Sum the predictions before dividing. Predict the observed total lies between one half and twice the prediction in the same pool. This tests clustering beyond one-point density. Also report shell ratios and do not treat overlapping tickets as independent trials.
3. **Ternary refinement.** Let h = floor(u/2). Keep a candidate in C if there exists a backward path from X through its last h odd steps, stopping just before the earliest of these odd steps, consistent with the remaining past survival heights and with space for u-h earlier odd steps. Use integer inverse branches and no starting-shell test at that earlier cut. Predict that the same pooled calibration error, measured by absolute log2(observed/predicted), will be no larger using C in place of A. This asks whether resolving part of the actual reverse tree helps after recalibration. G must be contained in C.
4. **New shells.** Extend the previous genuine census at d to m = 37 and 38, without fixing u. Predict zero complete joint tables on four distinct entrances in each new shell, and at least one passing selection before full table equality in each. Use the previous common (v, continuation histogram) and cross-terminal tests. Report any merger effects separately. These shells have no ambient-denominator claim.

Zero prediction with zero observations is uninformative. A single zero in a calibration comparison gives infinite log error. Strata with fewer than four candidates contribute zero prediction. If both errors are infinite, call hypothesis 3 inconclusive. Report actual exceptions and any resource or implementation deviations. No stopping based on outcomes.

## Verification and scope

Check the small cases by independent direct iteration or explicit sides, verify nested sets and exact integer thresholds, and cross-check the larger-shell procedure against previously published counts. Distinguish deterministic finite comparisons from theorems. Any extra analyses or altered conditioning are exploratory. The target for theory is a uniform estimate retaining all four integer lifts and the terminal tests. A finite zero or a fit to the calibration model does not prove it.
