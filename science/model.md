# Problem and operational model

A receiver cannot generally tell which carriers have been replaced by maximally mixed states. If an external monitor knows the locations, it can tell the receiver. The usual erasure-channel model supplies that information without charging its size. We ask how much of the location record is indispensable when the data encoding already saturates the quantum Singleton bound.

## Data, noise, and monitor

Fix integers $`q\ge2`$, $`1\le t\lt n/2`$ and let

```math
k=n-2t,\qquad K=q^k,\qquad N=\binom nt.
```

The logical input has dimension $`K`$. An isometry $`V:\mathbb C^K\to (\mathbb C^q)^{\otimes n}`$ encodes it in $`n`$ labelled carriers. The only restriction on $`V`$ is that it corrects every erasure of at most $`t`$ carriers **exactly when their locations are known**. In particular the code saturates the quantum Singleton bound. No stabilizer or linear-code assumption is imposed on the converse.

The environment chooses a uniform $`t`$-subset $`E\subseteq[n]`$ and replaces its carriers:

```math
\mathcal N_E(\tau)=\frac{I_E}{q^t}\otimes\operatorname{Tr}_E\tau.
```

The tensor factors are restored to their original labelled slots. There is no additional detectable erasure state. This replacement is a uniform mixture of the $`q^{2t}`$ generalized Pauli errors supported in $`E`$ (including identities at some sites), not a promise that every replaced site happened to acquire a nonidentity error.

The monitor receives **only** $`E`$. It chooses a density operator $`\sigma_E`$ in a noiseless flag system of dimension $`D`$ and sends it to the receiver. The flag is independent of the logical input and the hidden Pauli choice conditional on $`E`$. Arbitrary mixed, nonorthogonal flags are allowed. A fixed-length classical message of at most $`D`$ symbols is the special case in which all flag states are diagonal in a common basis; arbitrary stochastic encoding is included.

There is no preshared entanglement, feedback, additional erasure record, postselection or access by the monitor to the data or syndrome. Shared classical randomness independent of the error and input does not weaken the bounds: condition on the shared seed and apply the same bound to each protocol.

The receiver applies an arbitrary joint completely positive trace-preserving (CPTP) decoding channel $`\mathcal R`$ from the corrupted carriers and flag to a logical output of dimension $`K`$. It need not measure a particular syndrome or follow a Pauli-decoder circuit.

## All-trial fidelity and charged resource

Let $`|\Phi_K\rangle`$ denote a normalized maximally entangled state between the logical input and a reference $`R`$ of dimension $`K`$, with projector $`\Phi_K=|\Phi_K\rangle\langle\Phi_K|`$. Put $`\mathcal V(\tau)=V\tau V^\dagger`$. The task is scored by the entanglement fidelity of the averaged output channel:

```math
F_e=\frac1N\sum_{|E|=t}
\operatorname{Tr}\!\left[\Phi_K
(\operatorname{id}_R\otimes\mathcal R)
\left((\operatorname{id}_R\otimes\mathcal N_E\mathcal V)(\Phi_K)
\otimes\sigma_E\right)\right].
```

This tests preservation of coherent logical information rather than only computational-basis data. All events and all hidden errors count. Full recovery means $`F_e=1`$, equivalently the averaged logical channel is the identity. Our approximate converse bounds this score for arbitrary decoding. A worst-event requirement implies the uniform-average requirement and is therefore also subject to the converse, but approximate achievability below concerns the stated uniform score.

The cost is $`D`$, the dimension sent by the monitor, or $`\log_2 D`$. A physical fixed-length binary implementation uses $`\lceil\log_2 D\rceil`$ bits for orthogonal classical tags or qubits for quantum tags. This is separate from the data width $`n\log_2 q`$ and from data-encoding and decoding gate costs. There is no QRAM assumption. We do not optimize gate complexity of a general decoder.

## Main claims

Let $`F_e^*(V,D)`$ denote the supremum of the uniform score over the monitor and receiver for fixed encoder $`V`$. Define

```math
p_j=\Pr\!\left[\operatorname{Bin}(t,1-q^{-2})\lt j\right],\qquad
m_j=\binom{n-j}{t-j},
```

```math
\eta_D=\begin{cases}
0,&n\ge3t,\\
\sqrt{D(1-1/N)}\,q^{-k},&2t\lt n\lt 3t.
\end{cases}
```

For every such isometric encoder and all integers $`1\le j\le t`$,

```math
\min\{1,D/N\}\le F_e^*(V,D)\le
\min\{1,m_jD/N+p_j+\eta_D\}.
```

In particular, for $`j=t`$, $`m_t=1`$ and $`p_t=1-(1-q^{-2})^t`$. This is a finite, explicit lower bound on the amount of location information needed for any target fidelity. Exact recovery requires $`D\ge N`$; the exact conclusion is a corollary of the prior error-conflict framework and the Singleton bound, as explained in [optimal rate](optimal_rate.md).

For an available family with $`t/n\to\alpha\in(0,1/2)`$ and $`q\ge n`$, uniformly for the exact encoders and for $`1\le D\le N`$,

```math
0\le F_e^*(V,D)-D/N\le o(1).
```

Moreover, at a fixed subcritical metadata rate $`\log_2 D/n\to r\lt h_2(\alpha)`$,

```math
-\frac1n\log_2 F_e^*(V,D)\longrightarrow h_2(\alpha)-r,
```

where $`h_2`$ is binary entropy. Classical tags attain the lower bound needed for both statements; the converse covers arbitrary quantum flag states. These are large-local-dimension results for exact quantum-MDS data encoders, not general fixed-qubit-size capacity or near-MDS coding statements.

See [Singleton geometry](singleton_geometry.md), the [metadata converse](metadata_converse.md), and the [optimal-rate argument](optimal_rate.md) for proofs. The [CSS construction](css_construction.md) supplies explicit attaining data-code families.
