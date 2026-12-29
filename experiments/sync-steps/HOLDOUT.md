# Additional replication plan

After looking at A through E, I found that the mean centered product was positive in all five samples for P11. Its pooled value was +0.000685 with a batch standard error of 0.000351. The cut and score choices were exploratory.

For a fresh check, use two independent streams of 40,960 H starts. Assemble them into one holdout F with 81,920 starts and all within-F pairs including between its two streams. Keep only pairs agreeing modulo 6 at all eight continuation boundaries. Use 64 equal draw batches, indexed cyclically. Do not pair any F row with A through E in this test.

The single primary diagnostic is the entry-weighted mean of (I_j−p_j)(I_(j+1)−p_(j+1)), averaged equally over six consecutive transitions. I_j is the event of at least six matching two-bit letters out of eighteen. The probability p_j uses both local weights, the common first parity and the common terminal residue modulo 3. Both indicators use the same pair. An independent local rearrangement predicts zero. Report the estimate, sign, and uncertainty with F separate regardless of direction. Additional outcomes are descriptive.
