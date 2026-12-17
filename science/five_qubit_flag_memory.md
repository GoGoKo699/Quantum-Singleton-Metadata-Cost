# One qubit of delayed erasure metadata for the five-qubit code

Shared scientific result of [Quantum-Erasure-Flag-Compression](https://github.com/GoGoKo699/Quantum-Erasure-Flag-Compression), [Quantum-Delayed-Syndrome-Decoder](https://github.com/GoGoKo699/Quantum-Delayed-Syndrome-Decoder), and [Quantum-Singleton-Metadata-Cost](https://github.com/GoGoKo699/Quantum-Singleton-Metadata-Cost).

## Model and results

Use the perfect $`[[5,1,3]]`$ code. Independently of the encoded logical state, a uniformly random unordered pair of sites is selected, and both sites are replaced by $`I/2`$. A monitor knows only the pair and sends one unassisted qubit, encoding the pair before the decoder receives data or syndrome. Compare immediate flag measurement, with unlimited classical storage, against retaining the flag until the arrival of the data, with arbitrary joint recovery. No shared entanglement, extra message, or postselection is allowed. The objective is all-trial logical entanglement fidelity, i.e. the mean recovered overlap with the initial maximally entangled logical-reference pair.

| Optimization | Fidelity | Status |
|---|---:|---|
| Early, any flag states and immediate POVM | $`41/80=0.5125`$ | Exact |
| Retained, at most two effective outcomes per syndrome; any flag states | $`(47+9\sqrt5)/128\approx0.52441103`$ | Exact |
| Retained, arbitrary joint recovery; prescribed decagon flags | $`(47+9\sqrt5)/128`$ | Exact |
| Retained, arbitrary recovery and any flags | $`0.52441103\ldots\le F^{\rm opt}_{\rm e}<0.528`$ | Proven bracket |

## Exact 160-case K5 reduction

Take stabilizer generators `XZZXI`, `IXZZX`, `XIXZZ`, `ZXIXZ`, and logical representatives `XXXXX`, `ZZZZZ`. Replacement by $`I/2`$ is exactly the uniform Pauli twirl, also on an entangled input. Enumerate every pair and all sixteen two-site Pauli strings, so all 160 cases have equal probability. Identity factors are included; errors on separate pair labels remain separate trials.

Encode Paulis as $`I=(0,0), X=(1,0), Y=(1,1), Z=(0,1)`$. For strings $`(x,z)`$ and $`(x',z')`$ the commutation bit is $`x\cdot z'+z\cdot x'\pmod2`$. The four bits against the stabilizer generators give the syndrome; the two bits against the logical representatives partition errors of the same syndrome into logical classes. A fixed syndrome correction only relabels them.

For each pair the sixteen syndromes occur exactly once. The zero syndrome has ten identity cases; each other syndrome has ten cases partitioned into class sizes 4,2,2,2. The pairs are the edges of $`K_5`$; the size-four class is a vertex star, and the other three classes are perfect matchings of the complementary four vertices. Each partition occurs three times. In generator order the exact enumeration is:

| Vertex | Syndromes | Star pairs | Three matching classes |
|---|---|---|---|
| 1 | 0001, 1010, 1011 | 12, 13, 14, 15 | 23 & 45; 24 & 35; 25 & 34 |
| 2 | 0101, 1000, 1101 | 12, 23, 24, 25 | 13 & 45; 14 & 35; 15 & 34 |
| 3 | 0010, 1100, 1110 | 13, 23, 34, 35 | 12 & 45; 14 & 25; 15 & 24 |
| 4 | 0110, 1001, 1111 | 14, 24, 34, 45 | 12 & 35; 13 & 25; 15 & 23 |
| 5 | 0011, 0100, 0111 | 15, 25, 35, 45 | 12 & 34; 13 & 24; 14 & 23 |

Write $`G_{v,j}`$ for class $`j`$ of vertex $`v`$ (the star is $`j=0`$), $`\rho_e`$ for the flag state of edge $`e`$ and $`A_{v,j}=\sum_{e\in G_{v,j}}\rho_e`$. If $`t_v`$ is the sum of conditional fidelities for the ten cases of that vertex's nonzero syndrome, then

```math
F_{\rm e}=\frac{10+3\sum_{v=1}^5t_v}{160}.
```

The identity syndrome contributes ten at optimum and all cases are included.


## Exact reduction of arbitrary joint recovery to a flag POVM

The Pauli mixture makes syndrome sectors orthogonal and incoherent. Measuring syndrome loses no recovery information, and a fixed syndrome-dependent isometry identifies the damaged data in a sector with one logical qubit $`L`$. Conditional on logical class $`j`$, the logical reference $`R`$, damaged logical qubit and flag $`F`$ are in state $`\Phi_j\otimes\rho_e`$, where $`\Phi_j`$ is the normalized Bell-state projector induced by the logical Pauli. They satisfy $`\sum_j\Phi_j=I_{RL}`$.

Consider any CPTP recovery $`\mathcal R_v:LF\to L_{\rm out}`$. Define the flag operator $`M_{v,j}`$ by the linear functional

```math
\operatorname{Tr}(M_{v,j}\rho)
=\langle\Phi|(\operatorname{id}_R\otimes\mathcal R_v)
(\Phi_j\otimes\rho)|\Phi\rangle.
```

It is nonnegative on positive flag operators, so $`M_{v,j}\succeq0`$. Summing over the complete Bell basis and using normalization gives

```math
\begin{aligned}
\sum_j\operatorname{Tr}(M_{v,j}\rho)
&=\langle\Phi|I_R\otimes\mathcal R_v(I_L\otimes\rho)|\Phi\rangle\\
&=\frac12\operatorname{Tr}\mathcal R_v(I_L\otimes\rho)
=\operatorname{Tr}\rho.
\end{aligned}
```

Trace preservation on every trial implies $`\sum_jM_{v,j}=I_F`$. Conversely measuring any such flag POVM and applying its logical Pauli realizes the same score. The exact retained optimum for fixed flags is therefore the minimum-error discrimination problem

```math
t_v=\max_{\substack{M_j\succeq0\\\sum_jM_j=I}}
\sum_{j=0}^3\operatorname{Tr}(M_jA_{v,j}).
```

The dual minimizes $`\operatorname{Tr}Y`$ subject to $`Y\succeq A_{v,j}`$ for every class. These are the usual optimal-measurement primal and dual programs (Watrous, Section 3.1). Write $`\rho_e=(I+r_e\cdot\sigma)/2`$ with $`\|r_e\|\le1`$, and define

```math
n_j=|G_{v,j}|,\qquad
V_j=\sum_{e\in G_{v,j}}r_e,\qquad
A_{v,j}=\frac{n_j I+V_j\cdot\sigma}{2}.
```

For $`Y=(tI+w\cdot\sigma)/2`$ the geometric dual inequalities are

```math
t\ge n_j+\|w-V_j\|,\qquad j=0,1,2,3.
```

Primal and dual attain the same optimum by strict feasibility. No projective-measurement assumption was made; outcomes are grouped by the four logical corrections. Pure flags suffice at global optimum: for fixed retained POVMs the objective is separately affine in each flag state.

## Exact early optimum

An immediate measurement yields a classical channel $`p(z|e)=\operatorname{Tr}(E_z\rho_e)`$. Given outcome and subsequent syndrome, choose the largest posterior-weight class; the same Bell-functional argument without a quantum flag proves that randomization cannot improve the score. Each immediate outcome therefore determines a policy of one correction per vertex type. There are at most $`4^5`$ policies. Outcomes sharing a policy can be merged, so unlimited classical storage does not enlarge the decision set. The three copies of each partition may use the same maximizing class after relabeling.

The score is a linear reward in this prepare-and-immediately-measure channel. By the Frenkel–Weiner information storage theorem, the maximum linear reward with an unassisted dimension-two quantum message and a single measurement equals that with a classical two-state message. This applies before syndrome arrival, not to a later-measurement setting. An attaining classical bit is implementable via orthogonal flags.

Enumerate all $`2^{10}=1024`$ bit assignments $`b_e`$ to the ten pair labels. The exact optimization is

```math
S(b)=\sum_{v=1}^5\sum_{a\in\{0,1\}}\max_j\#\{e\in G_{v,j}:b_e=a\},
\qquad
F^{\rm early}_{\rm e}=\frac{10+3\max_b S(b)}{160}.
```

Exhaustive integer enumeration in `verify_singleton_sister.py` gives $`\max_b S(b)=24`$. In lexicographic pair order $`(12,13,14,15,23,24,25,34,35,45)`$ one attaining assignment is $`(0,0,0,0,0,1,1,1,1,1)`$. Thus

```math
\boxed{F_{\rm e}^{\rm early}=41/80.}
```

For completeness, the qubit special case admits a direct simulation argument. Write the coarse-grained POVM as $`E_i=w_i(I+m_i\cdot\sigma)`$, with $`\sum_i w_i=1`$, $`\sum_i w_i m_i=0`$ and $`\|m_i\|\le1`$. Independently of the input, sample an ordered pair of endpoints (i,j) with probability $`q_{ij}=w_iw_j(1-m_i\cdot m_j)`$. These probabilities are nonnegative and sum to one. For any outcome subset S, let W be the sum of its weights and V the sum of its weighted Bloch directions. The probability that the sampled pair intersects S is $`2W-W^2+\|V\|^2`$. Any prepared state's true probability of S is at most $`W+\|V\|`$; the difference between the intersection bound and this upper bound is $`(W-\|V\|)(1-W-\|V\|)\ge0`$ because the sum of the effects in S lies between zero and identity. The subset (max-flow/min-cut) conditions therefore allow the sender, knowing the preparation and the shared sampled pair, to select an endpoint with one classical bit so that every outcome has its specified quantum probability. Randomization cannot exceed the best deterministic bit strategy for a linear reward. This argument does not assume a two-outcome immediate POVM.


## Exact decagon encoding, including arbitrary joint recovery

In lexicographic pair order assign equatorial pure flags with Bloch angles

```math
\theta_e=\frac\pi5(0,3,1,4,6,9,7,2,5,8)_e,\qquad
r_e=(\cos\theta_e,\sin\theta_e,0).
```

Put $`\varphi=(1+\sqrt5)/2`$. Summing these ten decagon vectors according to any vertex partition gives, for some unit vector $`u_v`$,

```math
V_0=\sqrt5\,u_v,\qquad
\{V_1,V_2,V_3\}=\{0,-\varphi u_v,-\varphi^{-1}u_v\}.
```

The matching with vector $`-\varphi u_v`$ is 23 & 45, 15 & 34, 12 & 45, 15 & 23, and 12 & 34 for vertices 1 through 5 respectively. The verifier performs exact checks using the decagon Gram matrix, whose entries $`\cos(k\pi/5)`$ are in $`\mathbb Q(\sqrt5)`$.

All four class operators commute. On the $`+u_v`$ Bloch eigenvector the unique most likely class is the star, and on the $`-u_v`$ eigenvector it is the listed matching. Projectors $`(I\pm u_v\cdot\sigma)/2`$ with these labels attain

```math
t_v=\frac{4+\sqrt5}{2}+\frac{2+\varphi}{2}
=\frac{13+3\sqrt5}{4}.
```

An explicit dual certificate is

```math
Y=\frac{t_v I+w\cdot\sigma}{2},
\qquad
w=\left(1+\frac{\sqrt5-\varphi}{2}\right)u_v
=\frac{3+\sqrt5}{4}u_v.
```

This is diagonal in the same basis with the larger class eigenvalue on each eigenspace. It dominates all four class operators and has the displayed trace. The minimum eigenvalues for the two inactive dual differences are strictly positive, $`1/2`$ and $`\varphi/2`$. Complementary slackness rules out nonzero effects for the two inactive classes. The active differences have one-dimensional kernels on opposite Bloch eigenvectors, so completeness fixes their effects to the two projectors. Exactly two grouped outcomes are required and sufficient at each of fifteen nonzero syndromes; the zero syndrome needs one. Therefore

```math
\boxed{F_{\rm e}^{\rm decagon}=
\frac{10+15(13+3\sqrt5)/4}{160}
=\frac{47+9\sqrt5}{128}.}
```

Arbitrary entangling recovery cannot improve the value for these states.

## Exact globally optimized binary decoder

The score for optimum discrimination between two class operators with cardinalities $`n_j,n_k`$ is

```math
\frac{n_j+n_k+\max(|n_j-n_k|,\|V_j-V_k\|)}2.
```

Two matching classes alone give at most 4, while the star alone already attains 4. Thus an improved vertex chooses the star and one matching. A pattern selects one of the three matchings for each improved vertex or declines improvement. There are $`4^5=1024`$ patterns. For a pattern with $`h`$ improved vertices, let $`C`$ have one row per such vertex, +1 on its star, -1 on its selected matching and 0 otherwise. For the matrix $`r`$ of Bloch vectors,

```math
\sum_vt_v\le20-h+\frac12\sum_{i=1}^h\|(Cr)_i\|.
```

For used edges choose $`d_e>0`$ and dual numbers $`y_i`$ satisfying

```math
\operatorname{diag}(y)-C\operatorname{diag}(1/d)C^T\succeq0.
```

Choose unit directions $`u_i`$ of the rows of $`Cr`$. Then

```math
\begin{aligned}
\sum_i\|(Cr)_i\|
&=\sum_e r_e\cdot(C^Tu)_e\le\sum_e\|(C^Tu)_e\|\\
&\le\frac12\left(\sum_e d_e+\sum_e\frac{\|(C^Tu)_e\|^2}{d_e}\right)
\le\frac12\left(\sum_e d_e+\sum_i y_i\right).
\end{aligned}
```

The middle inequality is completion of a square; the last uses the matrix constraint. The excess over the star-only score 20 is at most

```math
-h+\frac{\sum_e d_e+\sum_i y_i}{4}.
```

The exact certificate `certify_binary_flag_optimum.py` exhausts 1024 patterns under the vertex-permutation action of $`S_5`$. It verifies 23 disjoint orbits including the all-inactive pattern. For the 22 non-golden orbits it supplies rational positive $`d_e`$ and rational $`y_i`$, checks strict positive definiteness by rational Schur complements (trivial when all vertices inactive), and bounds their excess scores below $`4635/1000`$.

The remaining golden orbit is represented by matching choices $`(0,0,1,1,2)`$ under the verifier's complement-matching order. Its certificate takes five $`d_e=\varphi`$ (zero-based edge indices 0,3,5,7,8), the other five $`d_e=\sqrt5`$ and all $`y_i=(1+3\sqrt5)/2`$. The matrix constraint is circulant in zero-based vertex order $`(0,1,3,2,4)`$ with first row

```math
\left(\frac{15-3\sqrt5}{10},\frac{5-3\sqrt5}{10},
\frac{\sqrt5}{5},\frac{\sqrt5}{5},\frac{5-3\sqrt5}{10}\right).
```

Its eigenvalues are zero twice and $`(5-\sqrt5)/2`$ three times, proving positive semidefiniteness by exact arithmetic in $`\mathbb Q(\sqrt5)`$. Its excess bound is

```math
-5+\frac{5\varphi+5\sqrt5+5(1+3\sqrt5)/2}{4}
=\frac{-15+15\sqrt5}{4}.
```

The prescribed decagon attains it, proving the exact global binary optimum $`F_{\rm e}^{\rm binary,opt}=(47+9\sqrt5)/128`$. This certificate optimizes all ten flag states, not only equatorial encodings, for the binary model.


## Global unrestricted upper bounds

The following arguments do not assume binary measurements or planar flags. For a fixed encoding, an optimal measurement is attained at an extreme POVM. A nontrivial extreme qubit POVM has only rank-one nonzero effects: a full-rank effect together with any other nonzero effect would permit a nonzero supported Hermitian perturbation transferred between the two, contradicting extremality.

Write the three matching effects as $`M_{v,j}=m_{v,j}I-y_{v,j}\cdot\sigma`$ for $`j=1,2,3`$. We may set $`m_{v,j}=\|y_{v,j}\|`$: any surplus scalar effect can be removed and added to the star effect, preserving feasibility and increasing its score since the trace of the star operator is 4 versus 2. This argument does not require the star to have rank one. Define

```math
s_v=\sum_{j=1}^3\|y_{v,j}\|,\qquad q_v=\sum_{j=1}^3y_{v,j},
\qquad s_v+\|q_v\|\le1 .
```

The inequality is equivalent to positivity of the remaining star effect $`(1-s_v)I+q_v\cdot\sigma`$. Let $`D`$ be the 15-by-10 matrix with rows the vertex star indicator minus one matching indicator. Collect $`y_{v,j}`$ as rows of $`y`$. For fixed effects the optimized flag vectors align with the rows of $`D^Ty`$ (choose arbitrary unit vectors when zero). Thus exactly

```math
G=\sum_v t_v-20=\sum_e\|(D^Ty)_e\|-2\sum_v s_v,
\qquad F_{\rm e}=(70+3G)/160.
```

### Incidence identities

Let $`H`$ be the 5-by-10 vertex-edge incidence matrix of $`K_5`$ and $`P`$ the projector onto the constant-vector subspace within each block of three matchings. Let $`J`$ denote an all-ones matrix, of the indicated size. Counting gives

```math
\begin{aligned}
HH^T&=3I+J,\\
D^TD&=4I+4H^TH-3J,\\
D^TPD&=(16H^TH-11J)/3,\\
D^T(I-P)D&=4\bigl(I-H^T(HH^T)^{-1}H\bigr).
\end{aligned}
```

Here $`D^TD`$ has diagonal entries 9, adjacent-edge entries 1, and disjoint-edge entries -3. The block-mean row of $`D`$ at vertex $`v`$ is $`(4H_v-\mathbf1)/3`$ (its three matchings partition the six nonincident edges). This gives the third identity, using $`H^T\mathbf1=2\mathbf1`$. Subtraction and inversion of $`HH^T`$ give the final identity. In particular the norm squared of the row-mean map is at most 16, and that of the mean-zero map is 4; their edge-space ranges are orthogonal. These identities have exact standard-library checks in `verify_global_flag_bound.py` and `certify_binary_flag_optimum.py`.

### Coarser bound: 17/32

Let $`k`$ of the five vertex POVMs be nontrivial at an extreme-point choice; the rest optimally choose the star alone. For nontrivial extreme POVMs express all effects in the conventional form $`M_j=(a_jI+b_j\cdot\sigma)/2`$ with $`\|b_j\|=a_j\le1`$ and $`\sum_j a_j=2`$. Put $`S=\sum_v\|b_{v,0}\|^2`$ and $`Q=\sum_v\sum_{j\ge1}\|b_{v,j}\|^2`$ for these vertices. Then $`S+Q\le2k`$ and row-mean and mean-zero matching coefficients have squared norms $`S/3`$ and $`Q-S/3`$. Using orthogonality and the spectral bounds above with total flag squared norm at most 10, Cauchy–Schwarz yields an upper bound on the sum of corresponding Bloch inner products:

```math
\sqrt{10\bigl(16S/3+4(Q-S/3)\bigr)}
=\sqrt{40(S+Q)}\le\sqrt{80k}.
```

The constant score is at most 3 in each nontrivial vertex and 4 for a trivial star choice. Including the factor $`1/2`$ in the Bloch expression gives

```math
\sum_v t_v\le20-k+\sqrt{20k}\le25
\qquad(0\le k\le5).
```

Consequently $`F^{\rm opt}_{\rm e}\le(10+3\cdot25)/160=17/32`$.

### Sharper bound using the exact binary optimum

Write $`G_b=(-15+15\sqrt5)/4`$ for the globally optimized binary excess. Define $`\delta_v=(s_v-1/2)_+`$ and $`\epsilon=\sum_v\delta_v`$. In a row with $`s_v\le1/2`$ the POVM is implementable as a mixture of binary POVMs: with weight $`2\|y_{v,j}\|`$ choose the projective measurement of matching $`j`$ against the star with appropriate orientation, and with remaining weight choose only the star. If $`s_v>1/2`$, scale all matching vectors in that row by $`1/(2s_v)`$ to obtain this form. The total removed norm of matching vectors is $`\epsilon`$. Each row of $`D`$ has six nonzero entries of magnitude one. The norm-sum term in $`G`$ changes by at most $`6\epsilon`$ and the negative contribution $`-2\sum s_v`$ improves by $`2\epsilon`$. The rounded strategy is bounded by $`G_b`$ because it is a mixture of binary decisions at each vertex, even after optimizing the common flags. Hence

```math
G\le G_b+4\epsilon.
```

For a second bound, decompose each matching vector as $`y_{v,j}=q_v/3+d_{v,j}`$ with $`\sum_j d_{v,j}=0`$. The uniform component of $`D^Ty`$ has on edge $`(a,b)`$ the vector $`(4/3)(q_a+q_b)-(1/3)\sum_vq_v`$. Its squared norm sum is

```math
\frac{16}{3}\sum_v\|q_v\|^2-\frac23\left\|\sum_v q_v\right\|^2 .
```

The mean-zero component is orthogonal by the incidence identities and has norm squared at most $`4\sum_{v,j}\|d_{v,j}\|^2`$. Thus with $`X=\|D^Ty\|_{\rm F}^2`$,

```math
X\le4\sum_v\|q_v\|^2+4\sum_{v,j}\|y_{v,j}\|^2.
```

For each vertex, the triangle inequality gives every matching-vector length at most $`(s_v+\|q_v\|)/2`$. Among nonnegative lengths with this cap and sum $`s_v`$, the squared-length sum is largest at $`(s_v+\|q_v\|)/2`$ and $`(s_v-\|q_v\|)/2`$, with remaining length zero. In particular

```math
\sum_j\|y_{v,j}\|^2\le\frac{s_v^2+\|q_v\|^2}{2},
\qquad X\le\sum_v(6\|q_v\|^2+2s_v^2).
```

Cauchy–Schwarz and $`\sqrt{10X}\le(10+X)/2`$ give

```math
G\le5+\sum_v(3\|q_v\|^2+s_v^2-2s_v).
```

When $`s_v\le1/2`$, use $`\|q_v\|\le s_v`$ to bound each contribution by $`4s_v^2-2s_v\le0`$. For $`s_v=1/2+\delta_v`$, use $`\|q_v\|\le1-s_v`$ to bound the contribution by $`-4\delta_v+4\delta_v^2`$. If $`\epsilon\le1/2`$ then $`\sum_v\delta_v^2\le\epsilon^2`$; otherwise use $`\delta_v^2\le\delta_v/2`$ (since $`s_v\le1`$). Thus

```math
G\le
\begin{cases}
5-4\epsilon+4\epsilon^2,&0\le\epsilon\le1/2,\\
5-2\epsilon\le4,&\epsilon\ge1/2.
\end{cases}
```

On the first interval this decreasing bound crosses the increasing binary-rounding bound at $`\epsilon_*=1-\sqrt{(G_b-1)/4}`$. Taking the maximum of their minimum and including the second interval gives

```math
\boxed{
F_{\rm e}^{\rm unrestricted,opt}\le
\frac{70+3(G_b+4\epsilon_*)}{160}
=0.527912237894\ldots <0.528.}
```

The simpler rational certificate in `certify_binary_flag_optimum.py` independently verifies the conservative cap $`0.52795`$ using the same row-mean/deviation spectral identities. The analytic refinement above gives the slightly tighter displayed number.


## Why binary recovery does not settle the unrestricted optimization

An exact four-outcome example for a different ten-state encoding shows why the fixed-state result is not a universal binary theorem. Choose one vertex partition. Encode three star labels at the north pole and one at the south pole, giving aggregate $`2z`$. Encode both labels in each matching identically with Bloch vector $`(-z+\sqrt3 e_j)/2`$, where $`e_j`$ are equatorial trine unit vectors. The three matching aggregates are $`-z+\sqrt3e_j`$. Here $`z`$ denotes the north-pole unit vector.

The dual choice $`w=6z/5`$ and $`t=24/5`$ saturates all four geometric inequalities. An attaining primal POVM is

```math
\begin{aligned}
M_0&=\frac{22}{25}\frac{I+z\cdot\sigma}{2},\\
M_j&=\frac{28}{75}\frac{I+u_j\cdot\sigma}{2},\qquad
u_j=-\frac{11}{14}z+\frac{5\sqrt3}{14}e_j,\quad j=1,2,3.
\end{aligned}
```

The four directions have unit norm, their trace weights sum to 2, and their weighted vectors sum to zero. Every effect is supported on the kernel of its dual slack; the score is exactly $`24/5`$. The four directions are affinely independent, so completeness weights are unique and strictly positive. Every optimal grouped POVM requires four nonzero effects for this syndrome. The optimal binary score is $`3+\sqrt3<24/5`$; two matching classes give at most $`7/2`$.

A three-outcome example uses two opposite equatorial directions for two matching aggregates and sets the third aggregate to zero using antipodal flags. The same dual score is attained with the star trace $`22/25`$ and two matching traces $`14/25`$ each. The third matching has positive dual slack. These are single-syndrome improvements, not claims of a better all-trial encoding; they show why arbitrary optimal POVMs cannot simply be assumed binary.


## Joint numerical search and remaining question

The numerical verifier `verify_joint_flag_optimization.py` searches jointly over ten arbitrary pure-state Bloch vectors. It solves the inner unrestricted discrimination problem via the dual geometric inequalities and active-set enumeration, checking primal feasibility and agreement with the dual objective at numerical tolerance. It then applies multistart continuous optimization using the state-direction derivatives. It neither confines flags to an equator nor assumes binary measurements.

The run in [joint_flag_optimization_report.json](../verification/joint_flag_optimization_report.json) used seed 730127 and 1000 random starts. The best random value was 0.5244110296679538, agreeing numerically with the prescribed decagon; the best value including the latter was 0.5244110296679539. All final support counts in this run were one or two outcomes per nonzero-syndrome type. An independent screening calculation with 300 random starts alternating weighted-ball dual flag measurements and pure-state best responses also reached the decagon. Neither is an exhaustive search of the continuous parameter space; neither excludes a better solution using three or four outcomes.

The rigorous global bracket is

```math
0.5244110296679539\ldots=\frac{47+9\sqrt5}{128}
\le F_{\rm e}^{\rm unrestricted,opt}\le0.527912237894\ldots.
```

The largest possible additional gain over the verified decagon is at most approximately 0.003502 in all-trial fidelity. **Open:** determine whether arbitrary optimized joint recovery exactly equals the binary optimum or exhibit an encoding that beats it. The decagon resolves the comparison with all early strategies regardless of this remaining question.

## Reproduction and references

Run the scientific verifiers from the repository root with Python 3:

```bash
python verification/verify_singleton_sister.py
python verification/certify_binary_flag_optimum.py
python verification/verify_global_flag_bound.py
python verification/verify_joint_flag_optimization.py --starts 1000 --seed 730127 --json /tmp/joint_flag_optimization_report.json
```

The [enumeration](../verification/verify_singleton_sister.py), [binary certificate](../verification/certify_binary_flag_optimum.py) and [matrix check](../verification/verify_global_flag_bound.py) use standard-library rational and quadratic-field arithmetic. The code is fixed: this does not establish the same finite optimum for arbitrary Singleton-saturating encoders or change the asymptotic metadata rate law. The numerical search requires NumPy and SciPy and is deliberately separate from the proof.

- Péter E. Frenkel and Mihály Weiner, [Classical information storage in an n-level quantum system](https://arxiv.org/abs/1304.5723), Communications in Mathematical Physics, 340, 563–574 (2015). Used for immediate-measurement linear-reward equivalence, not for delayed measurement settings.
- John Watrous, [The Theory of Quantum Information](https://johnwatrous.com/wp-content/uploads/TQI.pdf), Cambridge University Press (2018), Section 3.1, optimal state discrimination and semidefinite programs.

