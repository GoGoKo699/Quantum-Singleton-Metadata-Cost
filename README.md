# Quantum Singleton Metadata Cost

**Does a quantum code at its maximum exact erasure-correcting rate still need the complete loss-location record?** At the quantum Singleton boundary, neither a quantum flag nor redesigning an exact Singleton-saturating encoder removes the asymptotic metadata cost.

Encode k = n − 2t logical qudits into n physical qudits of local dimension q, exactly correcting every labelled t-site erasure. On each trial uniformly selected sites are replaced by maximally mixed states without visible location markers. The monitor learns their location set, not the encoded state or individual random errors, and sends a fixed D-dimensional flag. The receiver jointly decodes the flag and corrupted data. Logical entanglement fidelity scores every trial.

Write $`N=\binom{n}{t}`$ for the number of possible location patterns. For 1 ≤ D ≤ N, the best fidelity for **every** exact Singleton-saturating encoder satisfies

```math
\frac{D}{N}\le F_e^*(D)\le
\min\{1,D/N+1-(1-q^{-2})^t+\eta\},
```

where $`\eta=0`$ if n ≥ 3t, and $`\eta=\sqrt{D(1-1/N)}q^{-k}`$ if 2t < n < 3t.

The lower bound uses classical flags; the upper bound permits arbitrary quantum flag states and joint recovery channels. No preshared entanglement, access to individual error values, additional side channels or postselection are assumed.

## A sharp rate law

For fixed $`t/n\to\alpha\in(0,1/2)`$, $`q\ge n`$ and metadata dimension $`D=2^{Rn+o(n)}`$ with $`0\le R\lt h_2(\alpha)`$, where h₂ is binary entropy, a high-weight cutoff in the converse gives the sharp exponent

```math
-\frac{1}{n}\log_2 F_e^*(D)\longrightarrow h_2(\alpha)-R.
```

| Requirement | Consequence at the exact Singleton boundary |
|---|---|
| Exact logical recovery | D = N is necessary and sufficient. |
| Fixed fidelity f > 0, q ≥ n | $`D/N\ge f-o(1)`$ for fixed α in (0, 1/2). |
| Metadata rate below h₂(α) | Optimal fidelity decays exponentially with the stated exponent. |
| Quantum instead of classical metadata | The same asymptotic law holds; classical tags attain its leading rate. |

The exact compatibility observation follows from the earlier [Quantum-Erasure-Flag-Compression](https://github.com/GoGoKo699/Quantum-Erasure-Flag-Compression) graph theorem and the Singleton bound. The advance here is the quantitative all-encoder converse for imperfect recovery, including nonorthogonal quantum flags. It uses the maximally mixed code-projector marginals of quantum MDS codes and the finite trace budget of any recovery channel. When n < 3t, nonorthogonal error vectors require a separate overlap estimate.

## Finite-qubit sister result: storage timing matters

At the exact Singleton boundary, the five-qubit $`[[5,1,3]]`$ code with a uniformly random pair of maximally mixed replacements provides a complementary finite example. The monitor knows only the pair and sends one unassisted qubit before either the corrupted data or its syndrome arrives. All 160 equally likely pair–Pauli cases count.

| Receiver's use of the one-qubit flag | All-trial optimal logical entanglement fidelity |
|---|---|
| Measure before the syndrome; unlimited classical storage | $`41/80=0.5125`$ (exact) |
| Retain until syndrome; optimize all ten states and binary syndrome-conditioned decisions | $`(47+9\sqrt{5})/128\approx 0.524411`$ (exact) |
| Retain until syndrome; the specified ten equatorial states and arbitrary joint recovery | Same value (exact) |
| Retain until syndrome; arbitrary ten states and arbitrary joint recovery | Between $`(47+9\sqrt{5})/128`$ and $`0.52795`$ (proved); equality at the lower endpoint remains open. |

The winning equatorial encoding is the decagon permutation in the [shared proof](science/five_qubit_flag_memory.md). For those fixed flags, each nonzero syndrome needs exactly two nonzero grouped logical-class POVM effects; the zero syndrome needs only one. The binary global optimum is proved by finite exact certificates covering all choices. A multistart numerical search jointly optimizing all ten states with unrestricted syndrome POVMs found no improvement, but cannot certify the full global optimum. Arbitrary joint recovery reduces exactly to syndrome-conditioned flag discrimination; binary decisions need not be optimal for every other encoding.

This is a fixed-alphabet timing separation, **not** a change to the large-alphabet exponent or to the exact-recovery dimension cost above. It joins the earlier [Quantum-Erasure-Flag-Compression](https://github.com/GoGoKo699/Quantum-Erasure-Flag-Compression) and [Quantum-Delayed-Syndrome-Decoder](https://github.com/GoGoKo699/Quantum-Delayed-Syndrome-Decoder) results with the Singleton converse.

## Read the science

Start with the [model and claims](science/model.md), then follow [Singleton geometry](science/singleton_geometry.md), the [metadata converse](science/metadata_converse.md), and the [sharp rate law](science/optimal_rate.md). A [Reed–Solomon CSS construction and decoder](science/css_construction.md) supplies explicit attaining families.

| To understand | Read |
|---|---|
| Scientific story and reading routes | [Science index](science/README.md) |
| Resource implications and boundaries | [Interpretation](science/interpretation.md) |
| Established ingredients and nearby work | [Related work](references/RELATED_WORK.md), [bibliography](references/references.bib) |
| Finite-field examples and checks | [Verification](verification/README.md) |

## Learn and reproduce

The educational anchor is John Watrous, *The Theory of Quantum Information* (2018). The [learning route](learning/README.md) connects operator bases, channels, entanglement fidelity, entropy and error-correction geometry to the proof; its 30 milestones cover the background and new results. [LLM reading guide](llms.txt).

From the repository root:

```bash
python3 verification/run_all.py
```

The standard-library suite checks finite Reed–Solomon CSS instances with both orthogonal and nonorthogonal cross-pattern Choi error vectors, the exact five-qubit flag results and binary optimality certificates, rational fidelity counts, and navigation. The general theorem is established by the analytical proof; the calculations do not numerically certify every encoder or decoder.

## Scope

The code must already correct every labelled size-t erasure exactly and attain Singleton equality. The simultaneous large-block rate law uses local dimension q ≥ n and a fixed erasure fraction strictly below one half. We do not claim this law for approximately correctable or near-Singleton codes, fixed local dimension as the block grows, physical erasures visible to the receiver, or entanglement-assisted monitor links.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
