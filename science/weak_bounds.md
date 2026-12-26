# Why neither endpoint admits a small improvement

For the [noisy pair problem](noisy_pair.md), fix $`\lambda=36/[5(1+3\sqrt5)]`$. In the [five-vertex reduction](five_qubit_flag_memory.md) write $`S=20+G`$. The target is $`S=24`$, or $`F_{\mathrm e}=41/80`$. The ten messages can be optimized freely. Every branch and vertex may use all four logical decisions.

**Endpoint bounds.** For the two effects $`(I\pm tZ)/2`$, the optimal score is strictly below 24 whenever

```math
0\lt t\le 1/1000
\quad\text{or}\quad
249/250\le t\lt 1 .
```

Both endpoints $`t=0,1`$ attain 24. The first bound also covers arbitrary instruments whose recorded effects all have normalized Bloch radius at most $`1/1000`$. Such an instrument can tie only if each recorded effect is scalar, up to null outcomes. These bounds leave intermediate strengths undecided.

## A small amount of information in the record

We first quantify slack in the [direct storage proof](decagon_optimum.md). Denote the three matching effects in a vertex row by $`s_j I+y_j\cdot\sigma`$, with $`s_j=\|y_j\|`$. The star takes the remainder. Define per row

```math
s=\sum_j s_j,\qquad
P=1-2\max_j s_j,\qquad
Z_0=(s-1/2)_+ .
```

Here $`x_+=\max(x,0)`$. The gain from these POVMs applied directly after the noise satisfies

```math
G_{\mathrm{dir}}\le 4
-0.00056\sum_v P_v
-0.005\sum_v Z_{0,v}.
```

To see this, decompose each row independently into extreme POVMs. Each matching effect remains on its original ray, because its positive summands must vanish on its kernel. A deterministic row can therefore choose only the star. Use the direct proof's notation for an extreme realization. There are $`h`$ active rows with matching weights $`\ell_{vj}`$, and

```math
E=\sum_{v\ \mathrm{active}}\left(\sum_j\ell_{vj}-1/2\right).
```

Independently choose a matching in each active row in proportion to these weights. Leave the other rows inactive. Write $`B`$ for the event that the pattern is outside the golden orbit. The direct proof gives, conditional on the extreme rows,

```math
G_{\mathrm{dir}}\le 4-0.0028\Pr(B)-0.005E .
```

For clarity, when $`h\ge3`$ and $`E\le0.11`$, keep the individual pattern's diagonal-weight sum divided by four inside the expectation in the square completion. Its upper bounds outside the golden orbit are 7.491, 8.52 and 9.630 for $`h=3,4,5`$. In each case $`4+h`$ exceeds $`\lambda`$ times this bound by more than 0.0028. Golden patterns give zero difference. The variance estimate in the direct proof leaves a penalty per unit of $`E`$ of at least

```math
2-\lambda\left(1.11p_{\max}-2\kappa/\sqrt5\right)
\gt 0.005
```

with $`(p_{\max},\kappa)=(4.46,7/2)`$ for three or four rows and $`(4.24,16/5)`$ for five. Otherwise use its incidence bound

```math
G_{\mathrm{dir}}\le -h-2E+
\lambda\sqrt{20h-40E+80\min(E^2,E/2)}.
```

For $`h\le2`$ the constant radicand bound $`20h`$ suffices. For larger $`h`$ test $`E=0.11,1/2`$ by convexity on that interval. The bound with $`0.005E`$ added decreases thereafter.

Average now over the extreme rows. The expected excess is at least $`\sum_v Z_{0,v}`$ by convexity. At a given vertex the unconditional probability of selecting matching $`j`$ is at most $`2s_j`$, since active weights sum to at least one half. Given the other four choices, at most one choice can complete a golden pattern. Indeed, every selected matching edge must occur an even number of times, and changing one matching changes four parities. Independence gives $`\Pr(B)\ge P_v`$ at each vertex, hence $`\Pr(B)\ge\sum_v P_v/5`$. This proves the claimed slack.

### Moving the noise across an instrument

Write the recorded effects as $`F_i=w_i(I+m_i\cdot\sigma)`$, where $`\sum_i w_i=1`$, $`\sum_i w_i m_i=0`$ and $`\|m_i\|\le t`$. Sums can equally be integrals with respect to the trace measure. Fix a vertex. For each branch $`i`$ let $`M_{ij}`$ be its final matching effect and $`\beta_{ij}=\mathrm{Tr}(M_{ij})/2`$. For the instrument maps $`\mathcal I_i`$, form the ideal effects before any depolarization,

```math
\sum_i\mathcal I_i^*(M_{ij})=a_j I+y_j\cdot\sigma .
```

Reduce each matching scalar to $`s_j=\|y_j\|`$ and add the surplus $`U=\sum_j(a_j-s_j)`$ to the star. These are valid direct POVMs of the form just bounded. Let $`d_j`$ be the sum of the two matching message vectors minus the sum of the four star vectors, so $`\|d_j\|\le6`$. Put $`\delta=1-\lambda`$. In the identity part of the channel the effective matching operator is the ideal effect. In the replacement part it is $`\sum_i\beta_{ij}F_i`$. Since a matching contains two fewer edges than a star, this gives exactly

```math
\begin{aligned}
G&=G_{\mathrm{dir}}-2\lambda\sum_v U_v+
\delta\sum_v\Delta_v,\\
\Delta_v&=2s-2\sum_{i,j}w_i\beta_{ij}
+\sum_{i,j}w_i\beta_{ij}\,m_i\cdot d_j .
\end{aligned}
```

Choose $`*`$ maximizing $`s_j`$ and put

```math
\begin{aligned}
p&=\sum_i w_i(1-2\beta_{i*})_+,&
r&=\sum_i w_i(2\beta_{i*}-1)_+,\\
B_0&=\sum_i w_i\sum_{j\ne *}\beta_{ij},&
R&=\sum_{j\ne *}s_j .
\end{aligned}
```

The largest eigenvalue of $`M_{ij}`$ is at most $`\min(1,2\beta_{ij})`$. The ideal effect for the dominant matching is therefore bounded above by $`[1-(1-t)p]I`$, since $`F_i\succeq w_i(1-t)I`$. Its largest eigenvalue is at least $`2s_*`$, so $`p\le P/(1-t)`$. For the others use the same eigenvalue comparison $`2s_j\le2(1+t)\sum_i w_i\beta_{ij}`$ to get $`R\le(1+t)B_0`$.

Subtract $`1/2`$ from $`\beta_{i*}`$ in the dot product, using the zero mean of $`m_i`$. For $`t\le1/1000`$ this yields

```math
\begin{aligned}
\Delta_v
&\le(1+3t)p-P-(1-3t)r\\
&\quad+2R-(2-6t)B_0\\
&\le\frac{4tP}{1-t}+\frac{8tR}{1+t}\\
&\le\frac{8tP}{1-t^2}+\frac{8tZ_0}{1+t}.
\end{aligned}
```

The last step uses $`R=s-1/2+P/2`$. Multiplying by $`\delta`$ gives coefficients strictly smaller than the two direct penalties. Hence $`G\le4`$. Equality forces $`U=P=Z_0=0`$ in every row. The ideal POVMs then attain the direct optimum after noise and include two noncommuting sharp measurements by the decagon theorem. Each $`F_i`$ is jointly measurable with both, since the instrument and final measurement give their joint effects. A joint effect beneath a projector is supported in its range. Summing over the sharp outcomes shows that $`F_i`$ commutes with each projector and must be scalar. This rules out equality for the indicated positive weak strengths.

## A nearly projective first measurement

Every implementation of these two effects factors through their positive square roots followed by a branch channel $`\mathcal A_b`$. For full-rank effects compose the instrument map with conjugation by the inverse square root to obtain the channel. At rank one extend the map from its support by preparing a fixed state on the complement.

Let $`\epsilon=(1-t)/2`$. Write $`N=\mathcal A_b^*(\mathcal D_\lambda^*(M))`$ for each final class effect pulled back to the square-root output. Thus $`N=\lambda\mathcal A_b^*(M)+(1-\lambda)\mathrm{Tr}(M)I/2`$. For edge $`e`$ sum the five effects for its correct classes in the plus branch. Denote the diagonal entries in the $`Z`$ basis by $`A_e,A'_e`$. For the minus branch denote them by $`B'_e,B_e`$ in that order. Let $`C_e`$ sum the upper off-diagonal entries from both branches. The best message for this edge is a top eigenstate of

```math
\begin{pmatrix}
(1-\epsilon)A_e+\epsilon B'_e & z_e\\
\overline z_e &(1-\epsilon)B_e+\epsilon A'_e
\end{pmatrix},
\qquad
z_e=\sqrt{\epsilon(1-\epsilon)}\,C_e .
```

Thus $`S`$ is bounded by the sum of the ten largest eigenvalues, one per edge.

### The finite classical check

A policy chooses a single class at each vertex. Its reward vector counts correct choices on each of the ten edges. Join two policies when the sum of the coordinatewise maxima of their reward vectors is 24. The [exact enumeration](../verification/certify_weak_bounds.py) finds 165 nonisolated vertices and 180 edges in this graph on $`4^5`$ policies. It contains no triangle.

In the reverse order of optimization, 120 of the $`2^{10}`$ bit assignments achieve 24. For each, call a label good if it maximizes the count for that branch and vertex. All ties occur at one common vertex. Every ordered pair of good policies favors the prescribed branch on every edge by at least one. The following table covers the 360 ordered pairs.

| Tied branch and vertex choices | Total absolute reward gap | Minimum gap | Pairs |
|---|---|---|---|
| 1 | 14 | 1 | 120 |
| 2 | 16 | 1 | 60 |
| 2 | 18 | 1 | 120 |
| 2 | 20 | 2 | 60 |

In particular reversing the branches for an optimal assignment scores at most $`24-14=10`$ under any pair of good policies.

### Bounding coherence

Let $`c_{vj}`$ be the off-diagonal entries for one branch, including the star. At each vertex they sum to zero. The [incidence identities](five_qubit_flag_memory.md#incidence-identities) imply that the squared norm of their edge sums is at most $`4\sum_{v,j}|c_{vj}|^2`$. Indeed, the star entry is minus the sum of the three matching entries, so the edge sums are the negative transpose incidence map on the matching entries. The same bound holds for complex entries by treating real and imaginary parts separately.

Each entry has magnitude at most $`\lambda/2`$, and the sum of magnitudes per row is at most $`\lambda`$ by positivity and normalization of the POVM pulled back by the branch channel alone. Each branch contributes squared norm at most $`4\cdot5\lambda^2/2`$. Consequently $`\|C\|_2\le\sqrt{40}\lambda`$.

Set $`d=24-\sum_e\max(A_e,B_e)\ge0`$. The primed diagonal entries also give a classical score at most 24. Using the larger diagonal plus the magnitude of the off-diagonal to bound each eigenvalue gives

```math
S\le24-(1-\epsilon)d+
20\lambda\sqrt{\epsilon(1-\epsilon)}.
```

For $`0\lt\epsilon\le1/500`$ this is strictly below 24 if $`d\ge0.84`$.

For $`d\lt0.84`$ assign each edge to the larger unprimed diagonal. This assignment has integer optimum 24 because it scores more than 23. The total unprimed probability on bad labels over both branches and all vertices is at most $`d`$, since each costs at least one count. Replacing bad choices by good choices changes any signed edge gap by at most $`d`$. Thus the signed gaps of the actual diagonals in the matrix above are at least $`1-d-6\epsilon\gt0`$, using that each primed entry lies between zero and five.

The branch channel adjoint is positive and unital, so it preserves the scalar lower and upper operator bounds of each noisy effect. The ratio of primed to unprimed probability for any nonzero effect is at most $`(1+\lambda)/(1-\lambda)\lt30`$. Moving the primed probability on bad labels to good ones changes the reversed score by at most $`4\cdot30d`$, as every class has at most four edges. The sum of the larger diagonals is therefore at most

```math
24-(1-\epsilon)d-\epsilon(14-120d).
```

At the single vertex with ties, the squared norm of one branch's edge contributions is at most $`3\lambda^2/2`$. The three matching classes have size two and the star has size four, so the bound is $`2\sum_j|c_{vj}|^2+2|c_{v0}|^2`$. At each other vertex with unique good label, positivity gives $`\sum_j|c_{vj}|^2\le2p_{\mathrm{bad}}`$, where $`p_{\mathrm{bad}}`$ is its unprimed bad probability. Use positivity of the bad effects individually and of the complement of the good effect. Applying the incidence bound to these other rows and combining the two branches gives

```math
\|C\|_2\le\sqrt6\lambda+4\sqrt d .
```

For a positive diagonal gap $`g`$, the larger eigenvalue exceeds the larger diagonal by at most $`|z_e|^2/g`$. Since $`(\sqrt6\lambda+4\sqrt d)^2\le10.5+32d`$, it follows that

```math
S-24\le -(1-121\epsilon)d-14\epsilon
+\epsilon\frac{10.5+32d}{1-d-6\epsilon}.
```

Multiply the negative of this upper bound by the positive denominator. The resulting quadratic is concave in $`d`$. At zero its value is $`\epsilon(3.5-84\epsilon)\gt0`$. At $`d=0.84`$ it is at least $`0.758\cdot0.84\cdot0.148-37.38/500\gt0`$. This proves strict loss for $`249/250\le t\lt1`$. At $`t=1`$ the optimal classical assignment attains the target.

The [verifier](../verification/certify_weak_bounds.py) checks the graph, the enumeration, the parity argument and the scalar inequalities with exact arithmetic. The [direct certificate](../verification/certify_decagon_optimum.py) checks the matrix and variation inputs used above.
