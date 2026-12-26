# Why ten optimal flags form a regular decagon

Ten pairs of sites can fail in the perfect five-qubit code. Which ten messages give the decoder the best chance of recovering the logical qubit? The [code and syndrome reduction](five_qubit_flag_memory.md) gives an exact score for a particular equatorial decagon. The difficulty is that other encodings can need [three or four final decisions](five_qubit_flag_memory.md#when-a-fixed-encoding-needs-more-than-two-outcomes) in a syndrome sector. Here we optimize the states and the entire recovery together.

## The direct storage optimum

Fix the $`[[5,1,3]]`$ encoder. The pair is uniform among ten edges, both replacements are maximally mixed, and the monitor learns only the pair. It sends one unassisted qubit before data or syndrome arrive. Every trial counts. During the delay only this qubit is stored, with unreported isotropic noise acting on its Bloch vector by $`r\mapsto\lambda r`$, $`0\le\lambda\le1`$. The receiver can process the noisy qubit and damaged block jointly. Any initial qubit channel can be absorbed into the ten flag states. An input-dependent classical record across the delay would change the problem.

Set

```math
b=\frac{1+3\sqrt5}{4},\qquad
\lambda_*=\frac{9}{5b}\approx0.934070.
```

**Theorem.** For $`\lambda_*\le\lambda\le1`$ the optimal logical entanglement fidelity is

```math
F_{\rm e}^{*}(\lambda)=\frac{55+15b\lambda}{160}.
```

In particular, noiseless storage gives $`(47+9\sqrt5)/128`$. Direct storage ties the optimal immediate measurement at $`\lambda_*`$, wins above it and loses below it. Equality on the displayed interval forces the ten messages to be the regular decagon with the prescribed assignment, up to site relabeling and a common orthogonal transformation of the Bloch vectors. Uniqueness here concerns the flag states and the grouped measurement effects. Many physical implementations can realize them.

To attain the bound, send the [specified decagon states](five_qubit_flag_memory.md#exact-decagon-encoding-including-arbitrary-joint-recovery). Correct the zero syndrome directly. At any other syndrome measure along the sum of the four star vectors. Choose the star on the positive outcome and the matching with the most negative projection on the other. The star vector sum has length $`\sqrt5`$ and the opposite matching sum has length $`\varphi=(1+\sqrt5)/2`$. The sum of correct probabilities at each of the five vertices is $`3+\lambda(\sqrt5+\varphi)/2=3+b\lambda`$. Each partition occurs three times, and the zero syndrome contributes ten.

## What a general measurement can gain

Use the [Bell-state reduction](five_qubit_flag_memory.md#exact-reduction-of-arbitrary-joint-recovery-to-a-flag-povm). The ten rows of $`r`$ can be any prepared Bloch vectors in the unit ball. For each vertex $`v`$ the four edges incident to the vertex form a star. The other six split into three matchings of two disjoint edges each. Row $`D_{vj}`$ of the incidence matrix is the star indicator minus matching $`j`$. With $`t_v`$ the sum of correct probabilities at that vertex, define

```math
G=\sum_v t_v-20,\qquad F_{\rm e}=\frac{70+3G}{160}.
```

Guessing the star everywhere gives $`G=0`$. The [best immediate measurement](five_qubit_flag_memory.md#exact-early-optimum) gives $`G=4`$. We must prove $`G\le5b\lambda-5`$.

For any fixed encoding the objective is linear in each measurement. Choose an extreme optimum independently at every vertex. A deterministic vertex can choose the star. At each of the $`h`$ remaining vertices, every nonzero effect has rank one. Indeed, one could move a small positive multiple of a different nonzero effect to or from a full-rank effect without violating positivity, contradicting extremality.

Write the three matching effects as $`\ell_{vj}(I-u_{vj}\cdot\sigma)`$ with nonnegative weights and unit directions. A zero weight allows any direction. Define

```math
s_v=\sum_j\ell_{vj},\quad q_v=\sum_j\ell_{vj}u_{vj},\quad
\delta_v=s_v-\tfrac12,\quad E=\sum_v\delta_v.
```

These sums involve active vertices only. The star effect $`(1-s_v)I+q_v\cdot\sigma`$ has rank at most one, including the possibility of zero. Thus $`\|q_v\|=1-s_v`$ and $`0\le\delta_v\le1/2`$. The gain from substituting matching decisions for the star is exactly

```math
G=-h-2E+\lambda\sum_{v,j}\ell_{vj}u_{vj}\cdot(D_{vj}r).
```

### Excluding large excess weight

Write $`y_{vj}=\ell_{vj}u_{vj}`$, with zeros on inactive rows. The [incidence identities](five_qubit_flag_memory.md#incidence-identities) bound the squared norm of $`D^Ty`$ by 16 times the squared norm of the block means plus four times that of the deviations. The mean contribution to $`\|y\|_F^2`$ is $`\sum_v\|q_v\|^2/3`$. Each matching weight is at most one half since its effect is bounded by the identity. For a given sum $`1/2+\delta_v`$, concentrating the weights at $`1/2,\delta_v,0`$ maximizes their squared sum. Consequently

```math
\begin{aligned}
\|D^Ty\|_F^2
 &\le 4\sum_v\left(\|q_v\|^2+\sum_j\ell_{vj}^2\right)\\
 &\le 2h-4E+8\sum_v\delta_v^2,\\
G &\le -h-2E+\lambda\sqrt{20h-40E+80\sum_v\delta_v^2}.
\end{aligned}
```

The last step uses Cauchy–Schwarz and $`\|r\|_F^2\le10`$. This bound is strict against the target for $`h\le2`$ or $`E\ge 11/100`$. For $`h\le2`$ or $`E\ge1/2`$ use $`\sum_v\delta_v^2\le E/2`$. For $`3\le h\le5`$ and $`11/100\le E\le1/2`$ use $`\sum_v\delta_v^2\le E^2`$. The resulting square root is the norm of the vector $`(\sqrt{80}(E-1/4),\sqrt{20h-5})`$, hence convex. The endpoints in $`E`$ suffice. Both sides are affine in $`\lambda`$, so only $`\lambda_*,1`$ need checking. The [exact verifier](../verification/certify_decagon_optimum.py) checks all these comparisons.

## Randomizing the matching without losing the slack

There remain $`h=3,4,5`$ and $`E\le11/100`$. Pick one matching $`J_v`$ independently at each active vertex with probabilities $`\ell_{vj}/s_v`$. Put

```math
C_v=D_{vJ_v},\qquad a_v=2s_v,\qquad
U_v=a_vu_{vJ_v},\qquad A=C^T U .
```

This random choice is used only in the proof. The actual measurement can still use all its outcomes. With the Frobenius inner product we have the exact identity

```math
G=-h-2E+\frac{\lambda}{2}\,\mathbb E\langle r,A\rangle .
```

For each realized pattern choose positive diagonal weights $`d_e`$ on edges and $`p_v`$ on active vertices. The following **finite certificate** is provided by [exact rational and quadratic-field checks](../verification/certify_decagon_optimum.py). Use $`W=\mathrm{diag}(d)`$ and define the slack matrix

```math
N=\mathrm{diag}(p)-CW^{-1}C^T\succeq0,\qquad
d_e\le\sqrt5,\qquad p_v\le p_{\max},\qquad
\frac{\sum_e d_e+\sum_v p_v}{4}\le L_h .
```

| Active vertices | Patterns | $`L_h`$ | $`p_{\max}`$ | $`\kappa`$ |
|---|---|---|---|---|
| 3 | 270 | 7.491 | 4.46 | 7/2 |
| 4 | 405 | 8.52 | 4.46 | 7/2 |
| 5 | 243 | $`5b`$ | 4.24 | 16/5 |

There is a second condition on the same weights. For any two patterns differing only in their choice of matching at active vertex $`v`$, let $`a`$ be the sum of $`|\Delta d_e|`$ on that star and $`c`$ the sum on the four edges of the two distinct matchings. Then

```math
a^2\le(4-\kappa)(4-2c).
```

The verifier numbers the three matchings in the order of the [syndrome table](five_qubit_flag_memory.md#exact-160-case-k5-reduction), starting at zero, and uses 3 for inactive vertices. It expands representative patterns under all site permutations. Most edge weights in thousandths are 1618, 1927 or 2236 according as zero, one or at least two selected matchings contain the edge. One orbit represented by $`(0,0,1,0,1)`$ uses a separate vector. The [golden orbit](five_qubit_flag_memory.md#exact-globally-optimized-binary-decoder) represented by $`(0,0,1,1,2)`$ uses exact $`\varphi,\sqrt5`$ and $`p_v=2b`$. Every other five-vertex pattern has total divided by four at most 9.630. The code checks positivity by exact elimination away from the golden orbit and verifies its kernel separately. It checks all 3,645 unordered changes of a single active matching. An outward allowance of one thousandth per golden weight in a difference suffices for the last condition.

### Why the residual matters

For each edge, complete the square and use $`\|r_e\|\le1`$ to get

```math
2r_e\cdot A_e\le d_e+\frac{\|A_e\|^2}{d_e}
                 -\frac{\|A_e-d_e r_e\|^2}{d_e}.
```

Summing the middle term over edges gives $`\mathrm{Tr}(U^T C W^{-1} C^T U)`$, bounded by $`\sum_v p_va_v^2`$. Set $`Z=A-Wr`$. Since $`a_v^2=1+4\delta_v(1+\delta_v)`$,

```math
\begin{aligned}
G\le {}&\lambda L_h-h
 +\sum_v\delta_v[\lambda p_{\max}(1+\delta_v)-2]\\
&-\frac{\lambda}{4\sqrt5}\mathbb E\|Z\|_F^2.
\end{aligned}
```

Dropping that last term would allow a gain from splitting weight across several outcomes. To control it, project onto the centered functions of each independent $`J_v`$. These spaces are mutually orthogonal for the expected Frobenius inner product, so

```math
\mathbb E\|Z\|_F^2\ge
\sum_v \mathrm{Var}\bigl(\mathbb E[Z\mid J_v]\bigr).
```

Here variance means mean squared distance from the mean. Compare two distinct values $`j,k`$ of $`J_v`$, coupling the other independent choices identically. Write $`x=\|u_{vj}-u_{vk}\|`$. The change in $`A`$ is independent of those other choices. Its row lengths are $`a_vx`$ on the star, $`a_v`$ on the four changed matching edges and zero elsewhere.

The weights in $`W`$ **also change**. Expand the squared difference of the two conditional means of $`Z`$. Discard the nonnegative squared change of the mean of $`Wr`$. The cross term is bounded below by $`-2a_v\mathbb E_{\rm other}(ax+c)`$. Since $`a_v\ge1`$, this gives

```math
\begin{aligned}
\|\mathbb E[Z\mid J_v=j]-\mathbb E[Z\mid J_v=k]\|_F^2
 &\ge a_v^2\mathbb E_{\rm other}(4x^2+4-2ax-2c)\\
 &\ge \kappa a_v^2 x^2.
\end{aligned}
```

The second step uses the discriminant condition on the weights. For equal choices both differences vanish. Taking half the expectation over two independent draws at this vertex now yields

```math
\begin{aligned}
\mathrm{Var}(\mathbb E[Z\mid J_v])
&\ge\kappa a_v^2\mathrm{Var}(u_{vJ_v})\\
&=\kappa\big[(2s_v)^2-4(1-s_v)^2\big]
=8\kappa\delta_v .
\end{aligned}
```

The equality uses $`\mathbb E u_{vJ_v}=q_v/s_v`$. Substitution bounds the extra contribution per unit of $`E`$ by

```math
\lambda\left(1.11p_{\max}-\frac{2\kappa}{\sqrt5}\right)-2\lt0.
```

Thus $`G\le\lambda L_h-h\le5b\lambda-5`$. The last comparison is strict for three and four active vertices even at $`\lambda_*`$, and improves as retention increases. This proves the optimum over all messages and recoveries.

## Equality and the sharp threshold

Equality requires five active vertices, $`E=0`$, and probability one on golden patterns. In a golden pattern each edge occurs in zero or two selected matchings. Changing a single matching changes the parity on four edges. The support of an independent product distribution would contain such a neighboring pair if any coordinate had two possible values. Thus a single golden pattern is used.

Relabel sites to the representative above. In cyclic order $`(1,2,4,3,5)`$, let $`K`$ have rows $`(\cos(2\pi j/5),\sin(2\pi j/5))`$ for $`j=0,\ldots,4`$. The exact certificate verifies

```math
N=\frac{5-\sqrt5}{2}\left(I-\frac25 KK^T\right),
\qquad K^TK=\frac52 I.
```

The discarded slack $`\mathrm{Tr}(U^TNU)`$ must vanish, so $`U=KB`$ for a real two-by-three matrix $`B`$. All five rows have unit norm. Evaluating the quadratic form $`BB^T-I`$ on the five directions gives zero. Its constant, cosine and sine coefficients at the second harmonic therefore vanish by discrete orthogonality. Hence $`BB^T=I`$.

The remaining square forces $`r=W^{-1}C^TKB`$. The verifier computes the Gram matrix of these ten rows exactly. After a site permutation the Gram matrix equals that of the ten labeled directions in the construction. Thus a common orthogonal change of frame aligns every flag with its prescribed direction. In the common eigenbasis at each vertex the winning class on each eigenline is unique throughout this interval, since the negative outcome prefers the strongest matching over the star by $`b\lambda-1\gt0`$. This fixes the grouped effects even for a nonextreme optimum.

Finally, if a smaller retention attained the early benchmark, extra depolarization after storage at $`\lambda_*`$ would reproduce it. The adjoint of a strict depolarization sends every nonzero positive effect to a positive-definite one. This contradicts the required rank-one decisions at the threshold. The finite-dimensional optimization is compact, so a strict loss follows. The optimum below the threshold is left unspecified.

[Finite model and implementation](five_qubit_flag_memory.md) · [Exact checks](../verification/README.md#five-qubit-flag-memory) · [Related work](../references/RELATED_WORK.md#one-qubit-at-the-five-qubit-boundary)
