# Preregistration for the Johnson product test

Base a2fe9ad34d0ce472205f0179f10fd19a609ac2d1. This freezes the hypotheses and measurements before the new runs. The [previous paper](post-mark.tex) and its six shell and distance tables are known. The new objects are the fixed-weight product programs, the rate comparison, and matched-window counts on actual high rows. Logs are binary.

## Hypotheses

I will try to prove [Equation (22), page 18](../output/pdf/post-mark.pdf#page=18). My working hypothesis is that the two-point Delsarte constraints for fixed window weights alone cannot prove it. A homogeneous window with odd fraction near theta should already have a constant spectral contribution at least as large as the target. I will look for a strict inequality, a realizable family that defeats the relaxation, and a stronger test using exact integer data. A formal family would say nothing on its own about Collatz failure. A pair cut in the objective must never be treated as a forbidden distance in the entire population.

Use theta = 2/log(3) - 0.7, R and E from the last paper. The kernel is K(d) = 1.12^(m-d) 0.88^d for binary distance d. The two open intervals are (0.125,0.464) and (0.042,0.464) for d/m on U and V. Johnson distance is half of d in each fixed-weight window.

## Registered calculations

1. Evaluate the limiting uniform constant-weight rate at theta by the entropy maximum over distance. Compare with R, and locate the maximizing distance. Also evaluate the exact product expectation with equal windows of lengths b = 16,32,64,128,256,512,1024,2048,4096 and weight ceil(theta b), using a single window for the full rate and two such windows for the truncated rate on U. Subtract E for these rounded weights.
2. Run the two-point Delsarte linear programs on two identical Johnson spaces of length b = 12,14,16,18,20,22,24 with weight ceil(theta b), m = 2b. Use both sides, both population sizes M = 2^floor(c m) for c = 0.60 and 0.792. Report any case exceeding the ambient size as infeasible by volume. Use an ordered distance law of total mass one, diagonal 1/M for distinct words, the per-distance valency cap divided by M, and every product Delsarte inequality. Minimize and maximize the expected kernel restricted to the open interval, multiplying by 2^(-mE). Compare with 2^(Rm). Record the random distinct M-subset benchmark including self-pairs. Attempt to certify numerical comparisons independently of solver tolerances.
3. Enumerate S and the genuine high rows in G at m = 18,20,22,24,26,28. Use actual integer trajectories through 4m with multiplicities. As on page 18 assign a high row to U when wt(U) >= theta m and to V otherwise. On its assigned side use two consecutive windows of m/2 bits. Group J by side and both window weights. Refine to Q by adding the actual three integer residues modulo 6 at entrance, middle and exit of that side. No graph marks are required. These are finite diagnostics at coarser cuts, not the population of Equation (22).
4. Within each grouping and side count ordered pairs of distinct starts. Include equal words. Compare the mean of K over all such pairs with (i) independent uniform words at the two fixed window weights, (ii) for Q, independent uniform words among those also passing each local affine residue test modulo 6. Weight each reference by the actual ordered pair counts of its classes. Preserve the untrimmed comparisons. Also tabulate contributions inside the side's open interval, and after additionally requiring |X-X'| > 2^(0.37m) at all jointly active queries including the end and |Z-Z'| > 2^(0.396m). Use the original activity test a_i >= 0.55i. The forecasts on means use the full kernel without E. No forecast is based on the previous paper's already published ungrouped counts.

## Finite forecasts

Score each item as a conjunction. Publish failures and mark an undefined ratio or unresolved certificate inconclusive. No significance level or fitted asymptotic rate is claimed.

1. The limiting constant-weight exponent exceeds R by a positive amount below 0.00001. Its maximizing binary distance fraction lies strictly between 0.425 and 0.445.
2. With b = 24, c = 0.60, the feasible objective range straddles 2^(Rm) on both sides. With c = 0.792, the upper optimum on U is smaller than with c = 0.60 at this b.
3. At m = 24,26,28 on each side, the untrimmed J mean differs by less than 3% from its independent uniform fixed-weight prediction.
4. At each of those three lengths on each side, the untrimmed Q mean exceeds its weight-only prediction by at least 10%. Replacing the prediction by the local residue law reduces the absolute relative error by at least half.
5. At m = 26,28 on each side, in grouping Q, the simultaneous integer separation tests leave more than 90% of the kernel weight inside the distance interval.

Everything else, including any follow-up choice of tilt, profile, arithmetic restriction or derivation of a new sufficient condition, is exploratory. No gain in the asymptotic problem will be inferred from finite agreement.
