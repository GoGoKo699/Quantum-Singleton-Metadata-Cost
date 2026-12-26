# Related work and attribution

Citation keys match [references.bib](references.bib). The resource here is the dimension of a noiseless one-way monitor message containing only the replacement-event label, for a data code that corrects every fully labelled erasure of the prescribed size at exact Singleton saturation. Both the event and all of its depolarization branches are included in the entanglement-fidelity score. The comparisons below distinguish established ingredients from the approximate dimension–fidelity converse for that interface.

## Exact correction and MDS geometry

### KnillLaflamme1997

**Emanuel Knill and Raymond Laflamme, “Theory of quantum error-correcting codes,” Physical Review A 55, 900–911 (1997)** [KnillLaflamme1997]. [Publisher](https://doi.org/10.1103/PhysRevA.55.900), [preprint](https://arxiv.org/abs/quant-ph/9604034).

The exact error-correction criterion and its reference-preserving interpretation are established here. In particular, the scalar compression of the Kraus-product span describes exact correctability; the decoupling condition for erased subsystems used in our geometry proof is equivalent to exact recovery. The new converse permits imperfect decoding once the monitor dimension is restricted: the code is assumed exactly erasure-correcting only when the complete location record is supplied.

### GrasslBethRoetteler2004

**Markus Grassl, Thomas Beth and Martin Rötteler, “On optimal quantum codes,” International Journal of Quantum Information 2, 55–64 (2004)** [GrasslBethRoetteler2004]. [Publisher](https://doi.org/10.1142/S0219749904000079), [preprint](https://arxiv.org/abs/quant-ph/0312164).

The quantum Singleton bound and explicit MDS codes for lengths up to the local dimension are established coding results. Our [nested Reed–Solomon CSS construction](../science/css_construction.md) gives an explicit instance of the known MDS mechanism. Its purpose is to realize the data-rate boundary and supply an ordinary finite-field recovery procedure, not to claim a new quantum code family.

### HuberGrassl2020

**Felix Huber and Markus Grassl, “Quantum codes of maximal distance and highly entangled subspaces,” Quantum 4, 284 (2020)** [HuberGrassl2020]. [Publisher](https://doi.org/10.22331/q-2020-06-18-284), [preprint](https://arxiv.org/abs/1907.07733), [full paper](https://quantum-journal.org/papers/q-2020-06-18-284/pdf/).

Theorem 5 presents the purity of quantum MDS codes, with an entropy proof of the Singleton saturation conditions. The paper also develops weight distributions and marginal purities of the normalized projector state. The corresponding marginal-purity law, reconstructed in [our geometry proof](../science/singleton_geometry.md), is the inherited code-space ingredient. It is not itself a statement about the size of a monitor's side communication. We use it to derive a bound on the overlap of distinct error Choi vectors and combine that with an arbitrary recovery's trace budget; this permits both error-tolerant metadata compression and arbitrary quantum flags to be assessed on every exact MDS code.

## Flagged erasure and syndrome decoding

### BennettDiVincenzoSmolin1997

**Charles H. Bennett, David P. DiVincenzo and John A. Smolin, “Capacities of Quantum Erasure Channels,” Physical Review Letters 78, 3217–3220 (1997)** [BennettDiVincenzoSmolin1997]. [Publisher](https://doi.org/10.1103/PhysRevLett.78.3217), [preprint](https://arxiv.org/abs/quant-ph/9701015).

The usual quantum erasure channel provides orthogonal erasure indicators and its capacity is well established. That is not our hidden-location data interface: replacements occupy the original carrier slots in the original Hilbert space. The monitor's separate location message is charged and may be incomplete; our capacity-like metadata rate pertains to this resource, not the quantum transmission capacity of the standard erasure channel.

### GullansEtAl2021

**Michael J. Gullans, Stefan Krastanov, David A. Huse, Liang Jiang and Steven T. Flammia, “Quantum Coding with Low-Depth Random Circuits,” Physical Review X 11, 031066 (2021)** [GullansEtAl2021]. [Publisher](https://doi.org/10.1103/PhysRevX.11.031066), [full paper](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=931419).

Section II B treats Pauli noise with a classical record and maximum-likelihood decoding of a logical coset conditioned on the record and measured syndrome [Eqs. (10), (14)–(15)]. Known-location erasures admit linear syndrome inversion; the paper discusses the efficient surface-code treatment by Delfosse and Zémor [DelfosseZemor2020]. Our construction uses the standard known-location mechanism for CSS codes. Our converse, however, treats the dimension of an incomplete record as a resource and does not require the receiver to perform syndrome readout or Pauli maximum likelihood. It bounds every CPTP decoder, even one acting jointly on a nonclassical flag and the data.

## Communication with side information

### GregorattiWerner2003

**Matteo Gregoratti and Reinhard F. Werner, “Quantum lost and found” (2003)** [GregorattiWerner2003]. [Publisher](https://doi.org/10.1080/09500340308234541), [preprint](https://arxiv.org/abs/quant-ph/0209025).

Environment-assisted correction allows the measurement of an environment to extract information useful to the receiver. The monitor here does not possess the environment or the realized Kraus choice. It is supplied only a classical set label and communicates through a charged one-way fixed-dimensional message. A monitor able to identify the actual Pauli error would define a different task.

### MengRamamoorthy2025

**Ruoyu Meng and Aditya Ramamoorthy, “Quantum advantage in zero-error function computation with side information,” IEEE Transactions on Information Theory 71 (2025)** [MengRamamoorthy2025]. [Publisher](https://doi.org/10.1109/TIT.2025.3594298), [preprint v4](https://arxiv.org/abs/2402.01549v4).

This work compares quantum and classical communication for exact function computation with receiver side information, using chromatic and orthogonal-representation costs. That zero-error theory helps explain the graph characterization of fixed-encoder exact recovery in the earlier project below. It is distinct from our approximate entanglement-fidelity bound under Singleton saturation, where the receiver's corrupted quantum data need not be reduced to a fixed classical side-information variable.

## Closest project comparison

**[Quantum Erasure Flag Compression](https://github.com/GoGoKo699/Quantum-Erasure-Flag-Compression)**, scientific source at [aab16fc](https://github.com/GoGoKo699/Quantum-Erasure-Flag-Compression/tree/aab16fc13af3a9dff3cb5f66abac9b9fd744ef6c). This is the same monitor–receiver channel interface: a monitor gets only the event label, the receiver gets the replaced data and a dimension-charged flag, and exact correction must preserve an arbitrary reference-entangled input. The earlier work proves (i) a general conflict graph / exact classical chromatic and quantum orthogonal-rank theorem for every fixed individually correctable event family, (ii) the union rule for replacement errors, and (iii) the specific finite quantum advantage and robustness of its 18-qubit, 14-event design. For example, on that fixed code and uniform events the best two-bit classical fidelity is $`7167/7168`$, whereas two flag qubits attain one; a redesign respecting the given resource bounds can achieve exact recovery with one bit. Its separate repeated-block and delayed flag-memory results concern that fixed design. Relevant sources are its `science/model.md`, `science/rates.md`, `science/robustness.md` and `science/related-work.md`.

We import the exact conflict graph theorem and union rule. Combining them with the usual Singleton argument proves the complete conflict graph for our exact MDS code class. That **exact** observation alone is an application of established ingredients. In contrast, the main theorem here gives a dimension–fidelity bound for every exact Singleton-saturating encoder (including nonstabilizer encoders), arbitrary quantum flag states, all-trial imperfect recovery, and every joint receiver. It depends on the code projector purity and Choi recovery trace, not only on pairwise exact incompatibilities. The resulting approximate rate law persists when the encoder is redesigned within the MDS class. There is no conflict with the earlier finite quantum advantage: it uses a different data-rate regime and a specially structured event family.

Other nearby repository accounts include [Quantum Erasure Recovery Compiler](https://github.com/GoGoKo699/Quantum-Erasure-Recovery-Compiler), which receives full erasure masks and studies recovery gate costs; [Correlated Erasure Capacity](https://github.com/GoGoKo699/Correlated-Erasure-Capacity), which studies capacity with complete flags; and [Quantum Delayed Syndrome Decoder](https://github.com/GoGoKo699/Quantum-Delayed-Syndrome-Decoder), which treats supplied nonorthogonal records and memory before the syndrome. Their charged resources differ from the flag dimension at the exact Singleton boundary.

The comparison is targeted to these closely related models, not an exhaustive priority survey. In particular, the present theorem does not resolve the metadata rate of approximate near-Singleton codes, entanglement-assisted flags, variable-length communication or physical leakage records.

## One qubit at the five-qubit boundary

The [perfect five-qubit code](https://arxiv.org/abs/quant-ph/9602019) [LaflammeEtAl1996] supplies the data encoder. The [single-measurement equivalence](https://arxiv.org/abs/1304.5723) [FrenkelWeiner2015] gives the classical-bit reduction for immediate readout. [State discrimination with post-measurement information](https://arxiv.org/abs/quant-ph/0608014) [BallesterEtAl2006] studies decisions with later classical information. [Noise-resilient quantum random access codes](https://arxiv.org/abs/2411.07924) [KarthikEtAl2024] study retrieval of requested bits through noise. In the present task the monitor knows a hidden pair, the syndrome selects a partition of those pairs and every logical Bell overlap contributes to the objective.

The [shared finite-code account](https://github.com/GoGoKo699/Quantum-Singleton-Metadata-Cost/blob/c4f4a2ba2931e94d8e48660487442af7333297b5/science/five_qubit_flag_memory.md) with [Erasure Flag Compression](https://github.com/GoGoKo699/Quantum-Erasure-Flag-Compression/blob/ce6ab9f2d6e57967d8e6175a6cd6e7d3abad3417/science/five-qubit-flag-memory.md) and [Delayed Syndrome Decoder](https://github.com/GoGoKo699/Quantum-Delayed-Syndrome-Decoder/blob/f254e818c9854621c7e3d420990bdd22d349e53a/science/five-qubit-flag-memory.md) provides the Bell reduction, the decagon receiver, the binary optimization and the incidence identities. The [direct noise comparison](https://github.com/GoGoKo699/Quantum-Off-the-Wall/blob/fcc1dec3ff8c739f31b475b91b28b656138ff966/science/delayed-flag.md) derives the threshold for binary decisions and bounds unrestricted direct storage at retention 11/12. It also studies an early instrument with the prescribed decagon.

The [decagon theorem](../science/decagon_optimum.md) controls changes of the diagonal weights when one matching changes. A conditional variance estimate then proves optimality and rigidity over arbitrary message states and all joint recoveries. Its direct storage threshold assumes no input-dependent classical record across the delay.

## Educational background

**John Watrous, *The Theory of Quantum Information* (2018)** [Watrous2018]. [Publisher](https://doi.org/10.1017/9781316848142), [author's book materials](https://cs.uwaterloo.ca/~watrous/TQI/). The channel adjoint, Choi representation, fidelity and entropy analysis used here are standard tools. See the [learning bridge](../learning/ANCHOR.md) for their connection to this project.
