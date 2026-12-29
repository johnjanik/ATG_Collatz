# The four-block question

The sections below preserve the proposed bound and numerical comparisons from the review of the [synthesis](../output/pdf/synthesis.pdf) at revision `628cb2b`. Section numbering is retained for reference. [The new paper](../output/pdf/four-block.pdf) proves the absolute bound proposed in Section 2 by improving the exponent for all two-block survivors. The conditional tail and moment comparisons remain open.

## Notation

Use the shortcut map $T(n)=n/2$ on even inputs and $(3n+1)/2$ on odd inputs. Write $W_t$ for the number of odd inputs before time $t$, $\alpha=\log_2 3$, $p=1/\alpha$ and $s_t=\alpha W_t-t$. All logarithms below are binary unless indicated. The exact height identity is $\log_2(T^t n/n)=s_t+R_t$, with $R_t=\sum_{i<t,\ T^i n\ {\rm odd}}\log_2(1+1/(3T^i n))$ for positive $n$. A word survives through $t$ if $s_i\ge0$ at every $1\le i\le t$.

## 2. The proposed test after the second block

Put $Q=2^m$. Let $S_t$ be the starts in $[Q,2Q)$ surviving through $t$ and $H_{m,L}=|S_{Lm}|$. [Step 20](../output/pdf/synthesis.pdf) gives $|S_{2m}|\le2^{\beta m+o(m)}$ for $\beta=0.93350281$. All the initially free binary digits have already been used after $m$ steps. There is no fresh uniform draw of the high quotient. The proof below needs no Markov assumption.

**Large accumulated gain.** Put $U=\{n\in S_{2m}: W_{2m}\ge 7m/5\}$. Write $h$ for binary entropy. Then

$$
|U|\le 2^{(\gamma+o(1))m},\qquad
\gamma=\max\{h(.67),h(.73)+.67\alpha-1\}
 =.9149263727\ldots <\beta.
$$

To prove this, split at $r=W_m$. For $r>.67m$, the first $m$ parity bits identify the start in this shell. The binomial tail gives the first exponent. For $r\le.67m$, the next word has at least $.73m$ ones, giving at most $2^{h(.73)m}$ choices. Each choice fixes $y=T^m n$ modulo $Q$. For a surviving first word with ones at $i_1<\cdots<i_r$ indexed from zero, $i_j\le\alpha(j-1)$, so

$$
  Qy=3^r n+C,\qquad 0\le C/3^r=\sum_{j=1}^r2^{i_j}3^{-j}\le r/3 .
$$

Thus $y$ lies in $[3^r,3^r(2+r/(3Q)))$. There are $O(1+3^r/Q)$ possible integer lifts of its residue, and for each lift $n$ lies in an interval of length $r/3$. Sum over $r$. The polynomial factors cost $o(m)$ in the logarithm, which proves the claim.

**The remaining test.** Let $S=S_{2m}\setminus U$ and $\theta=2p-.7=.5618595071\ldots$. Define

$$
 B_m=\#\{n\in S:W_{4m}(n)-W_{2m}(n)\ge2m\theta\}.
$$

This only tests the final odd count in the next $2m$ steps. The same positive start supplies every step, even if the path has dropped below its earlier barrier. Survival through $4m$ implies $W_{4m}\ge4pm$. Consequently

$$
 H_{m,4}\le |U|+B_m.
$$

**First proposed theorem.** Prove $B_m\le 2^{(\beta-\epsilon)m+o(m)}$ for some fixed $\epsilon>0$. This would strictly improve the two-block exponent at four blocks. It suffices to get any exponential saving on $B_m/|S|$ when $S$ is nonempty. If the future parities were independent fair bits, their binomial tail exponent would be $2(1-h(\theta))=.0221391410\ldots$. Even a comparison losing a factor $2^{.02m+o(m)}$ relative to that tail would give a strict improvement. No such comparison for the genuine population has been proved.

One concrete route is to estimate the average of $2^{\lambda(W_{4m}-W_{2m})}$ over $S$, where $\lambda=\log_2(\theta/(1-\theta))$. An upper bound of $2^{.02m+o(m)}((1+2^\lambda)/2)^{2m}$ would suffice by Markov’s inequality. This exponential moment condition is stronger than the tail test. The central arithmetic difficulty is that $T^{2m}n$ fixes every future bit and is sampled with its original multiplicity. A proof must retain that weight. A four-block saving alone gives no induction for later blocks. A transition matrix would need a proof that its compressed state controls the continuation law under this conditioning. A spectral radius computed from unconditioned transitions would not do that.

## 3. Comparison with the exact uniform-address mean

For length $Lm$ the exact uniform-address mean is $E_{m,L}=|\mathcal W_{Lm}|/2^{(L-1)m}$, where $\mathcal W$ imposes every prefix inequality. Using only $2^{(1-L(1-h(p)))m}$ drops polynomial factors. At $m=34,L=3$ this substitution gives about 499 million in place of 3.85 million. An excess measured against the exponent alone at these sizes would be hard to interpret.

| $m$ | $H_{m,3}$ | $E_{m,3}$ | $H_{m,4}$ | $E_{m,4}$ |
|---:|---:|---:|---:|---:|
|20|1,922|2,015.56|620|696.67|
|22|5,563|5,567.36|1,915|1,907.74|
|26|47,361|47,475.25|14,277|14,289.01|
|30|441,114|441,070.85|105,965|106,080.20|
|34|3,852,599|3,849,295.74|839,491|839,726.71|

At $m=34$, conditioning the 21,205,363 survivors through 68 steps on their current odd count changes the chance of surviving all the way to 136 steps. The comparison column counts fair continuations subject to the same accumulated gain.

| $W_{68}$ | Starts | Survivors through 136 | Observed | Fair continuations |
|---:|---:|---:|---:|---:|
|43|2,396,948|3,320|0.139%|0.141%|
|47|2,263,138|165,624|7.318%|7.307%|
|50|254,758|66,884|26.254%|26.466%|
|53|12,055|6,911|57.329%|55.987%|

An identical loss in every state would need to explain this variation. With independent fair continuation, a starting surplus exceeding $(2-\alpha+\eta)m$ for fixed $\eta>0$ makes survival over the next $2m$ steps overwhelmingly likely, by a binomial deviation estimate and a union bound over the times. Thus one should count how often large surpluses occur. The calculation does not disprove an asymptotic inequality for the genuine integer population.

For the weaker test of §2, $|S|=19,003,889$ and $B_{34}=2,608,705$. The threshold is 39 odd inputs among the next 68. The observed rate is 13.7272%, against 13.7495% for a fair binomial tail. Only 456,299 of those starts survive every prefix through 136. The larger event is useful because a bound on it also bounds the smaller one.

**Reproduction.** Run `make reproduce-four-block` from the repository root. The [shell totals](../data/four_block_shells.csv), [weight groups](../data/four_block_groups.csv) and [signed changes](../data/four_block_steps.csv) use the genuine trajectories. The comparison columns use fair continuations. The [driver](../src/four_block.py) uses integer powers for every threshold and checks all starts directly through $m=15$.
