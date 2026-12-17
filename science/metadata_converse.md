# Universal metadata converse

The main approximate converse uses the [geometry of the maximally mixed code projector](singleton_geometry.md) and a dimension budget on the recovery effect. It does not require a particular receiver measurement, syndrome decomposition, or classical decision rule. In particular, nonorthogonal quantum flags and joint quantum decoding are covered.

## Recovery has a fixed trace budget

Averaging a single carrier over its Weyl unitaries gives the completely depolarizing channel: the phase average removes off-diagonal terms and the shift average makes the diagonal uniform. Applying this to the erased set gives

```math
\mathcal N_E(\tau)=\frac1{q^{2t}}
\sum_{P\text{ on }E}P\tau P^\dagger.
```

Let $`\mathcal R^\dagger`$ be the Hilbert–Schmidt adjoint of the stipulated joint decoder and define its reference–data–flag success effect

```math
A=(\operatorname{id}_R\otimes\mathcal R^\dagger)(\Phi_K).
```

Complete positivity and unitality of the adjoint imply $`0\le A\le I`$. Trace preservation of $`\mathcal R`$ gives a stronger, decoder-independent identity:

```math
\begin{aligned}
\operatorname{Tr}A
&=\langle\Phi_K| I_R\otimes\mathcal R(I)|\Phi_K\rangle\\
&=\operatorname{Tr}\mathcal R(I)/K\\
&=q^n D/K=Dq^{2t}.
\end{aligned}
```

The two occurrences of $`I`$ inside $`\mathcal R`$ denote the identity on its input, the data and flag; it has trace $`q^nD`$. The recovery effect is a positive operator on the reference and both decoder inputs. By the Weyl representation, its entanglement-fidelity score is

```math
F_e=\frac1{Nq^{2t}}\sum_{|E|=t}
\sum_{P\text{ on }E}
\operatorname{Tr}\left[A\left(|\psi_P\rangle\langle\psi_P|\otimes\sigma_E\right)\right],
```

using the vectors defined in [Singleton geometry](singleton_geometry.md#error-vector-geometry). Each summand before the weight $`(Nq^{2t})^{-1}`$ lies between zero and one. No success effect associated with a physical decoder can spend more than the trace budget in this identity. We will use a relaxation which imposes only positivity, the upper bound by identity and this trace, so the resulting bound necessarily applies to every CPTP decoder.

## Separate high- and low-weight errors

Fix an integer $`1\le j\le t`$. Conditional on the erased set, the Weyl labels are independently uniform at each of its sites. Their weight (number of nonidentity factors) therefore has law $`\operatorname{Bin}(t,1-q^{-2})`$. The contribution from all errors of weight less than $`j`$ is at most

```math
p_j=\Pr\!\left[\operatorname{Bin}(t,1-q^{-2})\lt j\right].
```

It remains to bound the contribution of the retained errors. A label $`P`$ of weight $`w\in\{j,\ldots,t\}`$ may arise from several events. Combine all its flag operators **before** testing Choi overlaps:

```math
T_P=\sum_{E\supseteq\operatorname{supp}(P)}\sigma_E.
```

Every summand has trace one and is bounded by identity, and there are exactly $`\binom{n-w}{t-w}`$ summands. In particular

```math
0\le T_P\le m_j I,\qquad
m_j=\binom{n-j}{t-j}.
```

Define the retained-error operator as a sum over **distinct** Pauli labels of weights between $`j`$ and $`t`$:

```math
W_j=\sum_{P:\ j\le|\operatorname{supp}(P)|\le t}
|\psi_P\rangle\langle\psi_P|\otimes T_P.
```

Then

```math
F_e\le p_j+\frac{\operatorname{Tr}(AW_j)}{Nq^{2t}}.
```

Grouping by label is essential. Even with orthogonal error vectors for distinct labels, a low-weight label can occur for many different erased sets. The multiplicity term prevents those repetitions from being miscounted as distinguishable events.

## Orthogonal regime: at most one third erased

If $`n\ge3t`$, all distinct retained error vectors are orthogonal by Lemma 1 of [Singleton geometry](singleton_geometry.md). Their flag blocks are bounded by $`m_j I`$, and hence $`W_j\le m_j I`$. The trace budget immediately yields

```math
F_e\le p_j+\frac{m_jD}{N}.
```

For $`j=t`$ each retained error has support exactly equal to the event, so $`m_t=1`$ and the sole additive term is the probability of a partial-support error,

```math
p_t=1-(1-q^{-2})^t\le t/q^2.
```

Even quantum flags cannot escape this bound: the only property of their density operators used here is $`0\le\sigma_E\le I`$.

## Nonorthogonal regime: more than one third but less than half erased

Suppose $`2t\lt n\lt 3t`$. Distinct error vectors can overlap if their combined physical support is sufficiently large. To handle all such overlaps, factor $`W_j=BB^\dagger`$: for each label $`P`$, let $`T_P=\sum_a\lambda_{Pa}|f_{Pa}\rangle\langle f_{Pa}|`$ be a spectral decomposition, and use the columns $`\sqrt{\lambda_{Pa}}|\psi_P\rangle\otimes|f_{Pa}\rangle`$ of $`B`$. Zero eigenvalues may be dropped. Let $`G=B^\dagger B`$ be its Gram matrix and $`H`$ the difference between $`G`$ and its block diagonal indexed by labels $`P`$. Each diagonal block consists of eigenvalues of $`T_P`$ and is bounded above by $`m_j I`$. Denote by $`\|\cdot\|_2`$ the Hilbert–Schmidt norm. Summing squared overlaps between distinct blocks gives

```math
\|H\|_2^2=\sum_{P\ne Q}
|\langle\psi_P|\psi_Q\rangle|^2
\operatorname{Tr}(T_PT_Q).
```

Expand each $`T_P,T_Q`$ into flag states from their respective events. Within one event, distinct labels are orthogonal. More generally, for a pair of events $`E,F`$ with $`|E\cup F|\le n-t`$, every distinct pair contributes zero. For the remaining pairs the [all-error overlap bound](singleton_geometry.md#error-vector-geometry) gives

```math
\sum_{P\ne Q\;\text{retained on }E,F}
|\langle\psi_P|\psi_Q\rangle|^2
\le q^{2(3t-n)}.
```

Since $`\operatorname{Tr}(\sigma_E\sigma_F)\le1`$, counting ordered distinct event pairs gives

```math
\|H\|_2^2\le N(N-1)q^{2(3t-n)}.
```

For a Hermitian matrix $`Y`$, use $`Y_+`$ for its positive part (replace negative eigenvalues by zero). Put $`C=(G-m_jI)_+`$. The diagonal blocks of $`G`$ are at most $`m_j I`$; thus

```math
\begin{aligned}
\|C\|_2^2
&=\operatorname{Tr}[C(G-m_jI)]\\
&\le\operatorname{Tr}(CH)\\
&\le\|C\|_2\|H\|_2.
\end{aligned}
```

Consequently $`\|C\|_2\le\|H\|_2`$ (also true if $`C=0`$). The positive eigenvalues of $`W_j=BB^\dagger`$ and $`G=B^\dagger B`$ agree including multiplicities. Because $`m_j\ge1`$, their positive parts after shifting by $`m_j I`$ therefore have the same Hilbert–Schmidt norm. In particular,

```math
\|(W_j-m_j I)_+\|_2\le\|H\|_2.
```

Since $`0\le A\le I`$, we also have $`\|A\|_2\le\sqrt{\operatorname{Tr}A}`$. Decomposing $`W_j`$ at the threshold $`m_j`$, applying Cauchy–Schwarz and using the trace budget gives

```math
\begin{aligned}
\operatorname{Tr}(AW_j)
&\le m_j\operatorname{Tr} A
+\sqrt{\operatorname{Tr}A}\,\|(W_j-m_j I)_+\|_2\\
&\le m_jDq^{2t}
+\sqrt{Dq^{2t}N(N-1)}\,q^{3t-n}.
\end{aligned}
```

Dividing by $`Nq^{2t}`$ proves

```math
F_e\le p_j+\frac{m_jD}{N}
+\sqrt{D(1-1/N)}\,q^{-k}.
```

We used no individual control of the receiver or assumption of simultaneous diagonalizability of its flag states. The Gram estimate is an aggregate overlap bound, not a claim that different erasure events have orthogonal error subspaces in this regime.

## Converse theorem

Combining both regimes and the trivial bound of one gives, for every allowed encoder and flag alphabet,

```math
F_e\le\min\{1,p_j+m_jD/N+\eta_D\},
\qquad 1\le j\le t,
```

with $`p_j,m_j,\eta_D`$ defined in the [model](model.md#main-claims). The proof does not rely on numerical verification. The construction and rate consequences are developed in [optimal rate](optimal_rate.md) and [CSS construction](css_construction.md).
