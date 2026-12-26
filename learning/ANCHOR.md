# Textbook bridge

## Single educational anchor

John Watrous, *The Theory of Quantum Information*, Cambridge University Press (2018), [DOI 10.1017/9781316848142](https://doi.org/10.1017/9781316848142). The author's [book page](https://cs.uwaterloo.ca/~watrous/TQI/) supplies the manuscript and chapter PDFs for personal reading. The chapter and equation numbers below use the standard-layout 2018 manuscript.

The book is a foundation for the project rather than the source of its metadata theorem. It supplies the linear-algebraic, channel and entropy machinery used in the proof. The exact-code geometry and finite-field construction are developed and attributed in the project's scientific account.

## Reading route

| Anchor section | What it supplies | How the project uses it |
| --- | --- | --- |
| [§1.1](https://cs.uwaterloo.ca/~watrous/TQI/TQI.1.pdf) | Tensor products, positive operators, inner products, trace and Schatten norms | Inner products of error vectors, spectral bounds and the Hilbert–Schmidt estimate in the nonorthogonal regime (especially equations 1.165–1.174). |
| [§2.1](https://cs.uwaterloo.ca/~watrous/TQI/TQI.2.pdf) | Registers, density operators, reductions and purifications | Reference-entangled code states, their physical marginals and equality of the nonzero reduced spectra of a pure state. |
| [§2.2](https://cs.uwaterloo.ca/~watrous/TQI/TQI.2.pdf) | Channels and their adjoints; Choi, Kraus and isometric representations | Express noise as a channel and pull the target test back through the decoder; Choi representation in equations 2.64–2.66, replacement and depolarizing channels in equations 2.144–2.155. |
| [§2.3](https://cs.uwaterloo.ca/~watrous/TQI/TQI.2.pdf) | Positive operator-valued measurements | A decoder induces a positive success effect on the supplied physical and metadata systems and the reference. |
| [§3.1](https://cs.uwaterloo.ca/~watrous/TQI/TQI.3.pdf) | State discrimination and semidefinite optimization | Convert the logical classes into weighted states and bound the reward of every flag measurement. |
| [§3.2.1](https://cs.uwaterloo.ca/~watrous/TQI/TQI.3.pdf) | Fidelity for density operators | Translate fidelity with a pure target into the target-projector expectation; distinguish this project's squared fidelity from the textbook's root fidelity. |
| [§4.1.2](https://cs.uwaterloo.ca/~watrous/TQI/TQI.4.pdf) | Discrete Weyl operators and Weyl-covariant maps | Write mixed-carrier replacement as a random Weyl error, use the orthogonal operator basis and count its possible support labels. |
| [§§5.1–5.2](https://cs.uwaterloo.ca/~watrous/TQI/TQI.5.pdf) | Classical and quantum entropy, including elementary quantum entropy properties | Convert the location count into a rate; show that equality in the code entropy budget forces maximally mixed physical marginals. |
| [§8.2](https://cs.uwaterloo.ca/~watrous/TQI/TQI.8.pdf) | Transmission of quantum information and reference decoupling (in particular the recovery argument around equation 8.329) | Understand why an exactly correctable erased subsystem is independent of the reference; the project's finite-block model supplies the exact constraint. |

## Translate the conventions

- The data code is a known isometry $`V`$ from a logical space of dimension $`K=q^k`$ to the joint physical space of $`n`$ carriers, each of dimension $`q`$. A normalized maximally entangled pair of logical and reference registers is denoted by $`|\Phi_K\rangle`$; applying the encoder on its logical half produces the purified code state.
- A Weyl error is a tensor product $`P`$ of local shift-and-phase operators. Its support is the set of sites at which the factor is not identity. In this project a replacement on a known set is mathematically the uniform mixture of all Weyl errors supported in that set; the sampled Weyl label is not supplied to the monitor or receiver.
- The textbook's Choi operator in §2.2 uses an unnormalized maximally entangled vector. Here the project uses normalized Choi states and normalized Choi vectors. In particular its entanglement fidelity, $`F_e`$, is the overlap with the projector onto $`|\Phi_K\rangle`$, not the square root of that overlap. All events count.
- The monitor's state $`\sigma_E`$ depends only on the loss set $`E`$; $`D`$ is the dimension available for it. The metadata is not required to be a classical record or a pure state. Unlike the reference system used to *test* the decoded logical coherence, there is no shared entanglement with the monitor.
- The textbook uses $`\|B\|_2`$ for the Frobenius or Hilbert–Schmidt norm, derived from the trace of $`B^\dagger B`$. This is the matrix norm used in the project later, not the trace norm or the diamond norm.

## From the anchor to the proof

The project starts from the particularly demanding data-code assumption: every fully labelled erasure of $`t`$ carriers is exactly correctable and the code saturates the Singleton dimension bound, so $`k=n-2t>0`$. This entails that the reference and any set of at most $`t`$ erased carriers are independent. Applying the entropy identities in §5.2 to two disjoint erased sets and the remaining carriers forces equality in subadditivity and in the entropy maximum. Varying the erased sets then proves maximal mixedness of each physical marginal of size up to $`n-t`$. This code-specific geometric step is reconstructed in the [Singleton geometry](../science/singleton_geometry.md).

The anchor's channel tools now lead to the resource constraint. Suppose $`\mathcal R`$ is the receiver's joint decoder. Its adjoint acts on the logical fidelity test to give an effect $`A`$:

```math
A=(\mathrm{id}_{R}\otimes\mathcal R^\dagger)
 (|\Phi_K\rangle\langle\Phi_K|),
\qquad 0\le A\le I,
\qquad \mathrm{Tr}A=Dq^{2t}.
```

Complete positivity and unitality of the adjoint give the effect inequalities. To see why the trace is fixed, evaluate the pulled-back effect against the identity on reference, data and metadata. On the decoder side of the maximally entangled target, the reduced state is the logical identity divided by its dimension. Thus the trace of the effect is the trace of the decoder's image of its input identity, divided by the logical dimension. Trace preservation makes that ratio $`Dq^n/K=Dq^{2t}`$. This trace is a budget for how many orthogonal error directions one decoder can correct, even when it processes arbitrary nonorthogonal quantum metadata jointly with the payload.

Distinct Weyl errors have orthogonal normalized Choi vectors whenever the union of their supports lies within a maximally mixed physical marginal. For erasure fractions up to one third this controls all relevant full-support errors exactly. Above one third but still below one half, the same marginal geometry bounds their total squared overlap; the Gram-matrix estimate converts that overlap into an explicit correction to the trace budget. The finite bound and the high-weight cutoff that produces a sharp fidelity exponent are the project's research-level extension, not results claimed from the textbook.

Continue to the [milestone map](MILESTONES.md), [formal model](../science/model.md) and [metadata converse](../science/metadata_converse.md).

## Finite-qubit timing bridge

The [five-qubit example](../science/five_qubit_flag_memory.md) reuses the same anchor, especially §§2.2–2.3 (channel adjoints and positive operator-valued measurements) and §3.2.1 (pure-target fidelity). Here the specific five-qubit stabilizer encoder allows projection onto the physical Pauli-error syndrome without loss for the averaged channel. For each syndrome, pull the four normalized logical Bell-state tests through the joint recovery to obtain four effects on the flag, whose sum is the identity. The best score is therefore a state discrimination problem on the one qubit rather than an assumption of a classical correction.

Before the syndrome there is one measurement. After the syndrome the receiver may choose a different measurement for each partition. In §3.1 the measurement reward is an average over weighted states. Here a class operator is the **sum** of the flag states in that class. Divide by ten to normalize a vertex, then restore its weight in the full score. For example, a strategy that always chooses the four-edge star has $`t_v=4`$ at each vertex and fidelity $`(10+3\cdot5\cdot4)/160=7/16`$.

The [optimality proof](../science/decagon_optimum.md) also varies the ten states. To follow that step, write a matching effect as a nonnegative multiple of a rank-one projector and sample its label proportionally to that weight. The receiver never has to sample this label. It is a way to express the score as a mean. The inner product in §1.1 then explains why retaining the squared distance in a completed square matters. If the matching direction varies, its variance consumes the gain that extra outcomes might have offered. At equality the five axes form a pentagon and the ten prepared states form a decagon.

## Applying the bridge to a noisy qubit

Use §§2.2–2.3 to keep the trace of each outcome when a filter acts before depolarization. Apply §3.1 to the four sums of class operators separately in each branch. In the [residual experiment](../science/noisy_pair.md), derive the three candidate binary gains only after proving that convex combinations dominate the discarded matchings. The tilted trine test illustrates why this order matters.
