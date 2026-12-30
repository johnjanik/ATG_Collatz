# Preregistration for the aggregate high-weight population

Base commit ead4e176daea6629162c4a98f7db55830a98c3c9. Frozen before computing the new projections, dispersion statistics or selection counts. Earlier studies published some shell sizes through 38, small-shell continuation tails and counts of four-row comparisons. These are background. No new shell outcome was used to choose the tests below.

## Hypothesis and samples

Use the shortcut map, S, N, B, H, d, t, sigma, w, u, v and R of *How many addresses can coexist?*, pp. 2–3. All starts are in [2^m,2^(m+1)). Keep all integer lifts. Count each start separately even after a merger and continue through 1. I conjecture that B_m/N decays exponentially. My stronger working hypothesis is that in the eight equal consecutive blocks of the continuation, the sum of the logarithms of the normalized collision probabilities on S is o(m). In particular it should eventually have rate strictly below 1-h(theta) per continuation bit, where theta=2/log2(3)-0.7 and h is binary entropy. The motivation is that each block uses only about m/4 bits of a population with much higher entropy. Arithmetic dependencies, especially mergers, could defeat this heuristic.

Exhaust the positive shells m = 20, 24, 28, 32, 36, 38, 40. The primary large shells are 28, 32, 36, 38, 40. Record N, B_m, |H| and the fair binomial tail Pr(Bin(2m,1/2) >= ceil(2 theta m)). Use exact integer thresholds. Keep all zeros, all shells, all blocks, and any missed forecasts. No outcome-based stopping. Validate on smaller complete shells as well.

## Block measurements

For j=0,...,7 set a_j=floor(2mj/8) and l_j=a_(j+1)-a_j, with a_8=2m. On S and separately H record each histogram of X_(2m+a_j) modulo 2^l_j. This is a relabeling of all block parity words. For population size P, put

    K_j = 2^l_j sum_x (count_j(x)/P)^2
    G = (sum_j log2 K_j)/(2m)
    F_j = P (K_j-1)/(2^l_j-1).

F_j is calibrated to mean one for independent uniform draws with replacement. The paper will distinguish a per-start bound from a count of pairs. The eight histograms come from the same starts.

1. Predict G on S below 0.001 on each primary large shell.
2. Predict F_6+F_7 > F_0+F_1 on S in at least four of the five primary large shells.
3. Predict G on H above 1-h(theta) on every primary large shell. This tests the effect of conditioning on the event. H is only a comparison population for this diagnostic.
4. Predict B_m/N within 1 percent relative of the fair binomial probability for each of the two new lengths 38 and 40 in this comparison. No independence is assumed among the starts.

## A necessary address test

Use H with s_t <= 0.294m. Group by (w,u,v,suffix), then also require the complete continuation four-letter histogram in a refined run. For every selection U of ceil(m/20) letter positions and each start, ask if its own group contains at least three distinct R values with that same selected list, including its own R. Record the number passing before selection, after selection summed over U, and after selection with addresses counted just once per (group,U,list,R). Divide start counts after selection by |H| times the number of selections. At these lengths the threshold of Corollary 3 rounds up to two. Holding the other three rows fixed needs an alternative separate from the same-side companion, hence the test with three addresses. We drop some labels, the second side and joint tests to get an upper bound for participating starts. The collapsed address count is a diagnostic. The full initial modulus already separates all starts at these lengths.

For the coarser run compare the selected start count with the forecast that holds each group and its address multiplicities fixed and redraws its letters independently and uniformly. For an anchor start, a different address with multiplicity c matches its list at least once with probability 1-(1-4^(-|U|))^c. Use the probability of at least two such different addresses and sum over anchors and selections. Pool the two largest shells by raw counts.

5. Predict strictly positive coarse passage below 1 percent after selection, and refined passage below one tenth of coarse passage in that pool.
6. Predict the observed coarse count exceeds the uniform-letter forecast in that pool. The expectation is that biased letters and mergers increase simultaneous agreements. A zero denominator in a ratio is inconclusive.

No finite result establishes a rate. Additional resolutions, estimates and comparisons are exploratory. Check small-shell histograms and address tests by direct orbits, including explicit selection enumeration, and compare with earlier shell counts where available.
