# Attainment, exact compression, and optimal rate

The [converse](metadata_converse.md) restricts arbitrary quantum flags. Here we supply a matching classical construction in the asymptotic regimes of interest, distinguish the finite exact statement from the approximate theorem, and derive the sharp fidelity exponent.

## Classical attainment

For every fixed data encoder satisfying the [model](model.md), each fully labelled $`t`$-set already has an exact CPTP recovery. Suppose $`1\le D\le N`$. Choose any $`D`$ distinct patterns as representatives and assign one orthogonal flag to each. Send its flag if the actual event is one of these patterns, and send an arbitrary representative's flag otherwise. The receiver applies the known-pattern recovery of the representative associated with its received flag.

Every representative pattern is recovered exactly, and the remaining branches are processed rather than discarded. Their entanglement fidelities are nonnegative. Since the event is uniform,

```math
F_e\ge D/N.
```

For $`D\ge N`$, send the full pattern index and achieve one. This construction requires only an orthogonal classical alphabet. It establishes the lower bound for every allowed encoder; [CSS Reed–Solomon codes](css_construction.md) provide explicit families in which the required known-pattern decoding can be implemented by syndrome and Pauli correction. No minimum gate count is asserted.

## Exact recovery and the earlier conflict framework

The related [Quantum Erasure Flag Compression](https://github.com/GoGoKo699/Quantum-Erasure-Flag-Compression) project already gives the exact graph characterization for the fixed-encoder event model. Two replacement events $`E,F`$ must have orthogonal flag supports if the code cannot correct the union erasure $`E\cup F`$. This follows from the Knill–Laflamme criterion on the joint data and flag Kraus products: nonorthogonal flag supports force all cross products of Weyl errors on $`E,F`$ to be scalar on the code, and those products span all operators supported on $`E\cup F`$. Its exact classical alphabet is the chromatic number of the resulting conflict graph; its quantum dimension is the complex orthogonal rank.

Here that graph is complete. If $`E\ne F`$, their union contains a subset $`A`$ of size $`t+1`$. Suppose the union were correctable, so $`A`$ is correctable. Choose a disjoint $`t`$-set $`B`$, possible because $`n\ge2t+1`$. Both sets are then correctable on the same code. On the remainder $`C`$ of size $`n-2t-1=k-1`$, the usual entropic Singleton argument gives

```math
\begin{aligned}
S(R)+S(A)&=S(BC)\le S(B)+S(C),\\
S(R)+S(B)&=S(AC)\le S(A)+S(C).
\end{aligned}
```

Adding implies $`\log_2 K=S(R)\le S(C)\le(k-1)\log_2 q`$, contradicting $`K=q^k`$. Thus all distinct flags must have orthogonal supports, including if they are mixed, and there are $`N`$ events. Exact decoding requires $`D\ge N`$. Full location information attains this dimension with classical flags.

The averaged entanglement-fidelity score of one is exact identity recovery: every event has positive probability and every event's fidelity is at most one, so every conditional logical channel must have Choi overlap one with the pure maximally entangled state. The exact conflict framework therefore applies to the score used here.

This exact conclusion is a corollary of the earlier graph framework and standard Singleton ideas, not the new approximate converse. The [related work](../references/RELATED_WORK.md) page explains the distinction.

## Fixed erasure fraction and nearly all location information

Let $`t/n\to\alpha`$ with a fixed $`0\lt\alpha\lt1/2`$, and take $`q\ge n`$ along available exact Singleton-saturating code families. For $`D\le N`$, the full-support cutoff $`j=t`$ gives

```math
\frac DN\le F_e^*(V,D)
\le\frac DN+\frac{t}{q^2}+\eta_D.
```

Here $`t/q^2\le 1/(2n)`$, and when the Gram correction is needed it obeys $`\eta_D\le\sqrt{N}\,q^{-k}`$. For fixed $`\alpha\lt1/2`$, $`k=n-2t`$ grows linearly and $`N\le2^n`$, so the latter term vanishes faster than $`2^{-cn}`$ for every fixed $`c\gt0`$. Hence the additive sandwich tends uniformly to zero even if the encoder and flag alphabet change with $`n`$.

In particular, if $`F_e\ge1-\varepsilon`$ for a fixed $`0\le\varepsilon\lt1`$, then

```math
D\ge(1-\varepsilon-o(1))\binom nt.
```

Thus entanglement fidelity close to one requires a flag dimension nearly as large as the number of locations, irrespective of whether the approximate flag states are orthogonal. For any fixed positive target fidelity, the logarithmic dimension requirement is

```math
\log_2D\ge n h_2(t/n)-O(\log n),
```

using the binomial coefficient asymptotics. In particular $`\log_2D/n\ge h_2(\alpha)-o(1)`$. To avoid assuming how quickly $`t/n`$ approaches $`\alpha`$, the finite logarithmic estimate uses $`h_2(t/n)`$. If the target fidelity tends to one and $`D\le N`$, then necessarily $`D/N\to1`$. Orthogonal flags with $`D/N`$ approaching the target suffice by the preceding construction.

This amount is a metadata cost measured in bits or qubits of fixed-length side communication. It is not a lower bound on the quantum data block's logarithmic dimension $`n\log_2 q`$, and its asymptotic fraction of that data size can vanish as $`q`$ grows.

## Sharp subcritical fidelity exponent

The preceding additive bound is insufficient to resolve exponentially small fidelities: the probability of even one identity error is only polynomially small when $`q`$ grows linearly with $`n`$. The higher-weight cutoff from the converse resolves this issue.

Write $`r=\lim_{n\to\infty}(\log_2D)/n`$, and suppose $`0\le r\lt h_2(\alpha)`$. Set $`g=h_2(\alpha)-r\gt0`$ and choose any constant $`a\gt g/2`$. For all sufficiently large $`n`$ let

```math
\ell=\left\lceil\frac{a n}{\log_2 n}\right\rceil,
\qquad j=t-\ell.
```

These are admissible cutoffs because $`t=\Theta(n)`$ while $`\ell=o(n)`$. Their multiplicities obey

```math
m_j=\binom{n-t+\ell}{\ell}=2^{o(n)},
```

by the bound $`\binom M s\le(eM/s)^s`$ for $`1\le s\le M`$. The discarded Pauli tail is the probability that at least $`\ell+1`$ of the $`t`$ erased sites have an identity factor. A union bound over groups of $`\ell+1`$ sites gives

```math
\begin{aligned}
p_j&\le\binom{t}{\ell+1}q^{-2(\ell+1)}\\
&\le\left(\frac{et}{(\ell+1)q^2}\right)^{\ell+1}\\
&\le 2^{-2an+o(n)}.
\end{aligned}
```

The last inequality uses $`q\ge n`$, $`\ell=a n/\log_2 n+O(1)`$ and $`\log_2(t/(\ell+1))=O(\log\log n)`$. The Gram correction, if present, vanishes faster than every exponential in $`n`$ as above. Finally, $`\log_2N/n\to h_2(\alpha)`$ and $`\log_2D/n\to r`$, so the same argument gives

```math
2^{-gn+o(n)}\le F_e^*(V,D)
\le 2^{-gn+o(n)}+2^{-2an+o(n)}+\eta_D.
```

Because $`2a\gt g`$, taking the negative logarithm and dividing by $`n`$ establishes the sharp exponent

```math
-\frac1n\log_2F_e^*(V,D)\longrightarrow h_2(\alpha)-r.
```

This is an all-trial fidelity exponent for the uniform pattern distribution and the stated family of data encodings. Classical flags attain it; no quantum flag of the same dimension can improve it, including a mixed, nonorthogonal encoding jointly decoded with the noisy quantum data. The result does not assert equality of finite optimal fidelities for classical and quantum flags below the exact threshold $`D=N`$.
