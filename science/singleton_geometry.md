# Geometry of exact Singleton-saturating codes

The maximally mixed projector state of a quantum maximum-distance-separable (QMDS) code has a known marginal purity law. We give a short derivation for the positive-logical-dimension regime of the [model](model.md), using the entropy argument for Singleton saturation; see [Huber and Grassl](../references/RELATED_WORK.md#hubergrassl2020) for established QMDS purity and weight distributions.

Define the reference–data purification and normalized code projector

```math
|\Psi\rangle=(I_R\otimes V)|\Phi_K\rangle,
\qquad \rho=VV^\dagger/K.
```

Exact correctability of an erasure of $`A`$ means the erased subsystem is decoupled from the reference in $`|\Psi\rangle`$. Equivalently,

```math
\rho_{RA}=\frac{I_R}{K}\otimes\rho_A\qquad (|A|\le t).
```

This is the standard exact error-correction/decoupling criterion. It holds for every such subset because the erasure location is stipulated known when defining the data code. We do not assume the limited-flag decoder itself is exact.

## Marginal purity at saturation

**Lemma 1.** Every marginal of $`\rho`$ on at most $`n-t`$ carriers is maximally mixed. Moreover, a subset $`U`$ of size $`u\gt n-t`$ has

```math
\operatorname{Tr}\rho_U^2=q^{-(k+n-u)}.
```

**Proof.** Partition the carriers into disjoint $`A,B,C`$ of sizes $`t,t,k`$. Purity of $`|\Psi\rangle`$ and decoupling of $`A`$ give

```math
\begin{aligned}
k\log_2 q+S(A)&=S(BC)\\
&\le S(B)+S(C)\\
&\le S(B)+k\log_2 q.
\end{aligned}
```

Exchanging the two correctable subsets gives the reverse inequality for their entropies. Consequently $`S(A)=S(B)`$ and all inequalities are saturated. Saturation of subadditivity and the entropy dimension bound implies

```math
\rho_{BC}=\rho_B\otimes I_C/q^k.
```

Fix a subset $`G`$ of size $`n-t`$. Apply the same identity with every $`k`$-subset $`C\subseteq G`$, the other $`t`$ elements of $`G`$ as $`B`$, and the complement as $`A`$. Because $`k\gt 0`$, each site $`i\in G`$ belongs to some such $`C`$; it follows that $`\rho_G=I_i/q\otimes\rho_{G\setminus\{i\}}`$ for every $`i`$. Successive partial traces of these identities show $`\rho_G=I_G/q^{n-t}`$. Smaller marginals inherit the same property.

For $`u\gt n-t`$, the complement $`U^c`$ has fewer than $`t`$ carriers and is decoupled from $`R`$. By the first part, $`\rho_{RU^c}=I_{RU^c}/(K q^{n-u})`$. Its nonzero eigenvalues equal those of $`\rho_U`$ since $`|\Psi\rangle`$ is pure, proving the second formula. $`\square`$

Combining both regimes gives the purity identity

```math
\operatorname{Tr}\rho_U^2
=q^{-\min\{u,2(n-t)-u\}}.
```

The large maximally mixed marginals in this identity refer to the **normalized projector state**, not to every pure codeword. The maximally mixed logical input provides the additional rank $`K`$ used in the entropy argument.

## Error-vector geometry

On a single carrier, use the $`q^2`$ Weyl unitaries $`X^a Z^b`$, where $`X|x\rangle=|x+1\bmod q\rangle`$ and $`Z|x\rangle=e^{2\pi i x/q}|x\rangle`$. Their tensor products, modulo phase, give one representative per Pauli label $`P`$. The support of a label is the set of sites on which its factor is not the identity. The basis is orthogonal in the normalized Hilbert–Schmidt inner product.

Associate to an error label its unit reference–data vector

```math
|\psi_P\rangle=(I_R\otimes P)|\Psi\rangle.
```

For two labels $`P,Q`$ with support union $`U`$,

```math
\langle\psi_P|\psi_Q\rangle
=\operatorname{Tr}(\rho P^\dagger Q).
```

By Lemma 1, if $`|U|\le n-t`$ and the labels are distinct, then $`P^\dagger Q`$ is a traceless nonidentity Weyl operator on $`U`$ and the inner product vanishes. In particular, all errors attached to any single $`t`$-set are mutually orthonormal. More strongly, when $`n\ge3t`$, all distinct labels of weight at most $`t`$ are globally orthonormal, even across different possible erasure sets.

For the remaining regime, we need a quantitative overlap bound rather than global orthogonality.

**Lemma 2.** Let $`E,F`$ be distinct $`t`$-subsets, $`h=|E\cap F|`$ and $`U=E\cup F`$ with $`u=2t-h`$. If $`u\gt n-t`$ then

```math
\sum_{P\text{ on }E,\ Q\text{ on }F}
|\langle\psi_P|\psi_Q\rangle|^2=q^{2(3t-n)}.
```

Here a Pauli on a set may include identity factors. If $`u\le n-t`$, overlaps between distinct labels in this sum are zero; the only nonzero terms come from equal labels supported on $`E\cap F`$.

**Proof.** Each error label on $`U`$ arises, up to phase, exactly $`q^{2h}`$ times as the product $`P^\dagger Q`$. On sites outside the intersection one of the factors is fixed; on each intersection site there are $`q^2`$ factorizations. Orthogonality of the Weyl basis gives

```math
\sum_{W\text{ on }U}|\operatorname{Tr}(\rho_U W)|^2
=q^u\operatorname{Tr}\rho_U^2.
```

Multiplying by $`q^{2h}`$ and using the second regime of Lemma 1 gives $`q^{2h+u-(k+n-u)}=q^{2(3t-n)}`$. In the first regime the distinct-label orthogonality already proved applies. $`\square`$

Thus when global error orthogonality fails, there is still a uniform Hilbert–Schmidt overlap bound reflecting the reduction dimensions of the code projector. The converse uses it without specifying a decoder or a stabilizer presentation.
