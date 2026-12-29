# Conditional costs and step probabilities along integer Collatz histories

This archive supports the ten-page study of synchronization at m = 126. All displayed probabilities are sample estimates or finite reference calculations. The counts refer to actual integer labels. The simulations do not prove a uniform asymptotic estimate.

## Start with the steps

Open results/H_steps.csv. There is one row per window and distinct exact entry-to-exit ratio, including possible steps with zero observations. All probabilities in the files are fractions. Sort by the numeric loss_bits field within each window. Import the ratio and large integer identifiers as text. Infinite loss means the exit count is zero.

* H_observed and H_total_weight compare the unrestricted H sample with independent permutations at each row's full 252-bit weight. H_gap_se is the batch standard error of their difference.
* mod6_observed, mod6_window_weights and mod6_with_residues refer to the same 135,542 pairs agreeing modulo 6 at all eight continuation cuts. Both references propagate all seven windows without imposing observed past disagreements. The last three columns give the corresponding values in the independent sample F.
* H_pairs is the unweighted number of pairs. The probabilities condition on entry survival. The cells field counts feasible integer (K,d) inputs to the ratio, including inputs with no observed pairs. The last-window step at 4.1072757562 bits has ratio 46483/2697.
* results/zoom.csv instead holds the incoming disagreement count fixed for each modulo 6 pair. This isolates the new increment on page 5. Page 7 and H_steps.csv predict earlier disagreements too.

## Population and samples

The shortcut map sends even x to x/2 and odd x to (3x+1)/2. For starts in [2^126,2^127), W_i counts odd inputs in the first i steps and s_i = W_i log2(3) − i. The eligible population S has s_i ≥ 0 through 252 steps and W_252 ≤ 176. Population G additionally has s_i ≥ −93.24 through step 504. Population H is the subset of G with u = W_504 − W_252 ≥ 142. All inequalities are checked by integer comparison. Y_j denotes the actual state at step 252 + 36j with j from 0 through 7.

The first 126 parity bits identify a unique start in the shell. Adding 2^i to a partial label preserves the first i parities and changes the next state by the odd number 3^W_i. The rank sampler counts descendants in the admissible prefix tree. It uses the high bit of the shell and rejects draws failing the remaining conditions. Under uniform independent ranks this is uniform sampling with replacement in the specified population. The generator here is mt19937_64. Inputs store n = n_hi * 2^64 + n_lo.

* A, B, C are the three existing samples from the earlier conditional-window study, each containing 64 batches of 4,096 S labels. Their seeds were 802312620, 1927347710 and 3284248120, incremented by the batch number. These contain 786,231 G labels including 19,757 H labels. The three archived transition tables are checked against direct counts.
* D and E add 49,152 H labels each, with seeds 1905084697 and 2674389439. F combines two further streams of 40,960 H labels with seeds 5538907211 and 5918298467. In F the proposal index restarts on row 40,961. The sampling logs give the rank count in high and low 64-bit words, then cumulative proposals, S, G and H counts. D through F use the draw index modulo 64 for batch assignment.
* The fast sampler unpacks 14-bit blocks. The unranking quotient is corrected by exact integer comparisons. Up to step 126, T^t(n)+1 ≤ (3/2)^t(n+1). For t = 126+d from there to 252, the affine main term is below 2·3^126·(3/2)^d up to d=50 and at most 2·3^176/2^d thereafter on surviving paths. The additive correction is at most (3/2)^176 − 1. Hence accepted states before the continuation fit in 256 bits. For the continuation only the next 252 parities enter the sampler. The low 256 bits suffice. All label analyses independently recompute exact states in Python, including the true quotient at time 504.
* Within the main H population, all pairs are formed inside A, B, C, D or E. In the unrestricted G comparison, pair within each original batch. Other G synchronization tests use all matching pairs within their sample. The labels old, fresh and within mean pooling counts in A–C, D–E and all available main samples respectively. The labels ABC and ABCDE in nested.csv include cross-sample pairs at k ≥ 4. The strict calculation uses ABCDE. F is analyzed separately. H and G overlap.

## Counting

Group the 252 continuation bits into 126 two-bit letters. In a window of 18 letters let f count previous mismatches, d current mismatches and K = 126 − f. One choice of seven positions applies to the whole path. Entry and exit counts for this pair are C(K,7) and C(K−d,7). The loss is the base-two logarithm of their ratio. Each step receives total entry count at its rational ratio divided by total entry count over pairs. When q earlier and a current tests are specified in window j, the two counts have common factors C(18(j−1)−f,q) C(18(7−j),7−q−a). Multiply by C(18,a) on entry or C(18−d,a) on exit. Take ratios of summed counts before taking logarithms. Divide by a to express cost per test. The one-due statistic sums over q before logs. The by_due table instead averages the individual conditional costs equally by cell.

The full fixed-total reference uses the hypergeometric overlap of two fixed-size sets. Given D different bits, the probability that exactly t letters contain differences is C(126,t) C(t,D−t) 2^(2t−D) / C(252,D) on the feasible range. Allocate those t letters by multivariate hypergeometric sampling. The local reference instead independently rearranges 36 bits on each row at its own window weight. The boundary correction fixes the incoming a parity bits and outgoing residue modulo 3^b. In this convention a is the binary exponent of a synchronization rule. Each window has at least b odd steps in every comparison using this correction. The affine formula then kills the dependence on the incoming state modulo 3^b. The pair DP counts weights, outgoing residues and letter differences with 128-bit integer counts. Normalized model calculations and probabilities use floating point.

## Tables and rules

| Files in results | Interpretation |
|---|---|
| population, windows, misses, misses_mean, near_four, loss_steps, step_cells | Unrestricted pair populations and all individual probabilities. The .csv.gz files are gzip-compressed CSVs. |
| successive, recurrence | Adjacent mismatch counts on one pair under the same incoming weight, with no extra survival condition between windows. |
| nested, nested_windows, nested_tests | M{modulus}k{k} requires equal W_252, u and first k continuation weights, plus equal residues at n, Y_0 through Y_k and Y_7. Modulus 1 imposes only the weights. The two count columns in nested_tests omit the common future factor. A missing stratum has no pairs. Blank costs indicate an undefined or nonfinite ratio. |
| strict_total, strict_windows, strict_steps | Full equality of all seven weights and W_252 across A–E including cross-sample pairings. Every occupied matching group contains two labels. The model standard deviation concerns the final live count across those 318 disjoint pairs. |
| boundary_summary, boundary_windows, boundary_tests, by_due | Pab requires equal residues modulo 2^a 3^b at all Y_j. Lab requires equal W_252, u and current window weights plus congruences at both ends of the current window. Cab also requires equality of cumulative weight at entry. Local groups can change with the window. |
| boundary_atoms, boundary_misses, boundary_high, boundary_last_steps, zoom | Observed and model probabilities at the observed previous f. The high event means at least six agreements out of 18. |
| positions, path_recurrence, corrected_misses | Unweighted letter agreements, entry-weighted adjacent indicators with conditional predictions, and mean discrepancies for each mismatch count. |
| full_path, full_distances, full_steps | P11 with both full-path references. For each pair, convolve the seven window laws, propagating a distribution starting at f = 0. Reweight by C(126−f,7) after propagation. TV is half the sum of absolute differences. CDF is the largest absolute cumulative gap. |
| held_out, holdout | Extreme steps from A–C evaluated on D–E, then the two diagnostics selected in A–E and evaluated separately on F. See HOLDOUT.md and SECONDARY.md. Full-path comparisons on F were added afterwards and are descriptive. |

The separated rule adds |n−n′| ≥ 2^93.240504 to equal W_252 and u. The pastj rule adds equal weights through 36, 72, …, 36j in the first half to the fully matched continuation weights. The cut conditions select existing integer histories. A reference shuffle can break other arithmetic constraints. It does not calculate the frequency of the required residue or weight patterns among eligible starts.

Standard errors delete one of 64 groups at a time across the relevant samples. Every pair incident to a deleted row is removed. Refit the weight mixture or subtract the corresponding predicted contributions. The squared error estimate is 63 times the population variance of the 64 deletion estimates. Standard errors are descriptive, particularly at rare steps and after selecting extremes. The number of pairs is not an independent sample size.

## Reproduction

Use Bash, a GNU C++17 compiler with 128-bit integers, Python 3.10 or later and NumPy. The analysis used NumPy 2.3.5. PDF rendering uses ReportLab 4.4.9 with DejaVu Sans and Liberation Serif at the Linux paths in report.py. Run the following from this directory, leaving assertions enabled. Intermediate files stay in build.

~~~sh
sha256sum -c SHA256SUMS
python3 check_final.py
bash reproduce.sh
REPORT=collatz-synchronization.pdf python3 report.py
~~~

The optional command below regenerates the original starts, compares the raw streams and checks the new sampler logs. It processes over a billion proposals.

~~~sh
bash redraw.sh
~~~

The archive's checksums apply before regeneration. Gzip timestamps and the final digits of floating point calculations can vary. The report contains explanatory text for these specific samples. Recheck that text if replacing any inputs.
