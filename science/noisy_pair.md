# Can a partial readout protect a single pair flag?

At the [direct-storage threshold](decagon_optimum.md), two very different preparations tie. The monitor can send one of two orthogonal states and the receiver can measure immediately. Or it can send one of ten decagon states and the receiver can wait for the syndrome. Can taking a classical record **and** storing a noisy residual beat both?

**What is settled.** Neither endpoint admits an improvement by a sufficiently small change of the first measurement, even after reoptimizing the messages. An arbitrary instrument cannot improve the decagon or any sufficiently close encoding. A possible advantage for other messages at intermediate strengths remains open.

## The experiment and its score

Keep the [five-qubit experiment](five_qubit_flag_memory.md) unchanged. A monitor knows the uniform pair replaced by maximally mixed qubits in the fixed $`[[5,1,3]]`$ code. It sends one unassisted qubit, with no information about the hidden Pauli values. The receiver acts before data or syndrome, keeping an unrestricted classical outcome and one residual qubit. The latter suffers unreported isotropic Bloch shrinkage

```math
\lambda=\lambda_*=\frac{36}{5(1+3\sqrt5)} .
```

All 160 trials count, with no postselection, other communication or preshared entanglement. The [Bell reduction](five_qubit_flag_memory.md#exact-reduction-of-arbitrary-joint-recovery-to-a-flag-povm) applies separately in each branch, including to subnormalized states. Each nonzero syndrome asks for a star or one of three matchings. Each of the five partitions occurs three times. Write $`S`$ for the sum over five rows and ten edges of success probabilities, summed over branches. The zero syndrome gives ten correct cases, so

```math
F_{\mathrm e}=\frac{10+3S}{160},\qquad
S=24\ \Longleftrightarrow\ F_{\mathrm e}=41/80 .
```

[Quantum-Flag-Memory-Capacity](https://github.com/GoGoKo699/Quantum-Flag-Memory-Capacity/blob/98bf428f1f2c7888380883fd41e951f7243fc42b/science/achievability.md) supplies the early measurement followed by storage of its square-root output. We use the timing and instrument here. No independent source block or compression rate is available.

## First test with ten free messages

For the effects $`(I\pm tZ)/2`$ use their positive square roots. A message with Bloch coordinates $`(x,y,z)`$ gives the two unnormalized residuals

```math
\frac14\left[(1\pm tz)I+\lambda
\left(\sqrt{1-t^2}(xX+yY)+(z\pm t)Z\right)\right].
```

For each branch and row, sum these over each class to get four matrices $`(w_j I+V_j\cdot\sigma)/2`$. The dual score is $`\min_c\max_j(w_j+\|c-V_j\|)`$. The [search](../verification/weak_search.py) checks primal and dual solutions, allowing all four labels. With the decisions fixed, the reward on each of the ten messages is affine, so each Bloch vector can be aligned with its own linear coefficient. Alternate the two steps.

| Strength | Best sampled row sum | Logical fidelity |
|---|---:|---:|
| 0 | 24.000000000 | 0.512500000 |
| 0.025 | 23.998972396 | 0.512480732 |
| 0.25 | 23.896889306 | 0.510566674 |
| 0.5 | 23.585001765 | 0.504718783 |
| 0.75 | 23.538488141 | 0.503846653 |
| 0.975 | 23.839880274 | 0.509497755 |
| 1 | 24.000000000 | 0.512500000 |

These are numerical lower bounds up to roundoff. At each of 41 equally spaced strengths we used 512 random and two structured starts with 72 updates and seed 730127. The highest interior sample occurred at 0.025. At a single vertex of the [tilted trine example](five_qubit_flag_memory.md#when-a-fixed-encoding-needs-more-than-two-outcomes), four outcomes give 4.673631130 at this noise level against 4.617856238 for the best binary decision. This tests a real failure of binary restriction.

The [endpoint proof](weak_bounds.md) goes beyond the search. Every implementation of the two effects gives **strict loss** for $`0\lt t\le1/1000`$ or $`249/250\le t\lt1`$. This includes branch channels before storage. The small-strength bound extends to any number of recorded effects with normalized Bloch radii at most $`1/1000`$.

## Arbitrary instruments and the decagon

The [general reduction and converse](https://github.com/GoGoKo699/Quantum-Flag-Memory-Capacity/blob/1492b02ea2d73e150d39b60d0107bba5ea8455e9/science/noisy-pair.md) refine to one Kraus operator per branch. Its unitary part passes through isotropic noise. The remaining effects are $`w(I+f\cdot\sigma)`$, with weights summing to one and $`\sum w f=0`$. For fixed messages the optimal score is the upper concave envelope of the branch score at zero. At most four branches suffice. Keep the same ten messages across them.

Here is a test on the **input** class operators, the sums of density matrices before the instrument. In each row choose one matching. Suppose each other matching operator is dominated in positive order by a convex combination of the star and the chosen matching. The combination may depend on the discarded label. Every branch map preserves this order, so either discarded decision can be replaced by randomizing the two retained decisions. Write the star minus the chosen matching as $`(2I+D_v u_v\cdot\sigma)/2`$, with unit $`u_v`$. Suppose further that

```math
3.8\le D_v\le3.9,\qquad
\sum_v u_{v}u_{v}^T\preceq(25/9)I.
```

**Then no instrument improves direct storage for these messages.** For one filter put $`t=\|f\|`$, $`x=f\cdot u_v`$, $`D=D_v`$. The gain over always choosing the star in that branch, divided by its weight, is the maximum of

```math
0,\quad -2-Dx,\quad
\frac{\lambda\sqrt{(D+2x)^2-(D^2-4)(t^2-x^2)}-2-Dx}{2}.
```

Indeed the filtered difference has trace $`2+Dx`$ and Bloch numerator $`\lambda(2f+DT_f u_v)`$, where $`T_f`$ leaves the parallel component unchanged and scales the transverse part by $`\sqrt{1-t^2}`$. Its negative part gives the gain. The first two entries allow deterministic decisions.

All three entries are at most

```math
\lambda D/2-1+(\lambda-D/2)x-t^2/4+9x^2/20 .
```

For the square root, take the tangent at $`t^2=x^2`$. The loss coefficient is at least $`\lambda(D-2)/4\gt1/4`$. For either deterministic entry, take the worst $`t=1`$. The difference from zero is decreasing on $`[-1,1]`$, and the difference from $`-2-Dx`$ is increasing. The respective endpoint gaps are $`1/5-(1-\lambda)(1+D/2)`$ and $`1/5-(1-\lambda)(D/2-1)`$, both positive.

Sum over rows and average the branches. The linear terms cancel. The matrix assumption makes the quadratic contribution nonpositive. The remaining constants are exactly the direct binary gains. The star baseline after averaging is 20.

For the [assigned decagon](five_qubit_flag_memory.md#exact-decagon-encoding-including-arbitrary-joint-recovery), the star sum is $`\sqrt5\,u_v`$ and the strongest opposite matching sum is $`-\varphi u_v`$, where $`\varphi=(1+\sqrt5)/2`$. Both other vectors are strictly between them. Matching their vectors by interpolation gives strictly larger trace, hence strict operator domination. Here $`D=\sqrt5+\varphi`$ and the five directions give $`\sum_v u_{v}u_{v}^T=(5/2)P`$ for the plane projector $`P`$. Thus

```math
S\le24-\tfrac18\sum_i w_i\|f_i\|^2.
```

All three input tests have strict margins there, so the no-improvement conclusion holds in an open neighborhood.

## Why nearly classical messages are also excluded

For any ten messages the immediate-readout optimum is at most 24. Its qubit measurement dual supplies a vector $`h`$ such that every deterministic policy $`p`$ satisfies

```math
\sum_e m_p(e)(1+f\cdot r_e)\le24+h\cdot f,\qquad \|f\|\le1 ,
```

where $`m_p(e)`$ counts correct vertices. Indeed the dual operator dominates each weighted sum of states and its trace can be raised to 24. Such vectors are bounded by 24 because the dual is positive.

At an optimal classical assignment $`r_e=\pm n`$, equality holds at both poles with the respective best policies. This fixes the axial component of $`h`$. The transverse component vanishes because a supporting affine gap zero at a pole has zero tangential derivative. Thus any sequence of such dual vectors for messages converging to this assignment converges to its unique vector.

Away from the poles, both signs occur with positive weight and the two noisy residuals have full rank. A branch attaining the chord between the two pole scores would have to use only labels optimal for both signs in each row. At least one row has disjoint optimal sets, since a single policy scores at most 20. The chord is therefore strictly above the branch optimum. By continuity this strict gap persists uniformly on the compact region outside any two small polar caps for sufficiently close messages.

At either pole, four of the five vertices have a unique best decision by the [classical enumeration](weak_bounds.md#the-finite-classical-check). Their winning operators strictly dominate all competitors because the noisy state has full rank. This persists in small caps for nearby messages. The remaining row's POVM can be performed immediately, since the other four decisions are fixed. Its pullback splits the filter into early subeffects, each answered by a deterministic policy. The affine dual bound sums over those subeffects to the same bound on the branch. Averaging proves $`S\le24`$ throughout a neighborhood of every optimal bit assignment.

## What a strict winner would require

At visibility one half the [companion proof](https://github.com/GoGoKo699/Quantum-Flag-Memory-Capacity/blob/1492b02ea2d73e150d39b60d0107bba5ea8455e9/science/noisy-pair.md) uses one common early measurement. Its policy graph and transverse second moment extend immediate optimality through $`17/33`$. At the crossing the bound is $`0.5125\le F_{\mathrm e}^*\lt0.522792`$.

For any frozen strategy let $`C,Q`$ be its row scores with the residual completely replaced or noiseless. The physical score is $`(1-\lambda)C+\lambda Q`$. We have $`C\le24`$ and $`Q\le15+5(1+3\sqrt5)/4`$. Beating 24 therefore requires both $`C\gt15`$ and $`Q\gt24`$. In particular if all five rows use a fixed pair of projective labels across branches, their replacement score is at most 15, even if the measurement axes vary. Neither that obstruction nor the sampled scores rule out general branch-dependent decisions between the proved endpoint intervals.
