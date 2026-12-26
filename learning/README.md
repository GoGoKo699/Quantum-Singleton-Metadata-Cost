# Learn the result

A code can survive a set of missing carriers if the receiver knows where the loss happened. This project separates that premise into two resources: the encoded quantum data and the independent message that tells the receiver which locations were lost.

The single educational anchor is John Watrous, *The Theory of Quantum Information* (Cambridge University Press, 2018). The [textbook bridge](ANCHOR.md) selects the relevant sections and explains how their notation supports the proof. The [30-milestone map](MILESTONES.md) connects those foundations to the project's contribution without requiring the entire book.

## A small example

Imagine four five-level carriers encoding two logical five-level carriers. An exact Singleton-saturating code can correct one erasure at any of the four sites, given the site. Instead imagine the lost carrier being replaced by a completely mixed carrier in its original slot. The receiver receives four carriers, but not the location. A monitor has the location and can send a message.

There are four possible singleton patterns. If the monitor sends one classical symbol regardless of the location, the receiver could always decode as if the first site were lost. It certainly succeeds when that site was lost, giving average entanglement fidelity at least 1/4. The identity-error part of the replacement can contribute success even when another site was lost. A dimension-two message can send a different tag for each of two representative patterns and reaches fidelity at least 1/2. Four orthogonal tags identify every location and allow exact correction.

For arbitrary dimension-two quantum metadata, even nonorthogonal and mixed, the converse gives

```math
F_e\le \frac{2}{4}+\frac{1}{25}=0.54.
```

The finite-dimensional correction term comes from the chance that a uniformly random local Weyl operator is the identity. The two representative tags therefore reach within 0.04 of the universal upper bound. Compare this with the explicit finite-field code and [verifier](../verification/README.md), which compute exact classical examples while the analytical converse covers every exact Singleton-saturating encoder.

## Follow the argument

- [Model and theorem](../science/model.md): identify the information granted to each party and the performance criterion.
- [Singleton geometry](../science/singleton_geometry.md): see why exact saturation constrains the physical marginal states.
- [Metadata converse](../science/metadata_converse.md): see how Weyl-error overlaps and the decoder trace budget constrain quantum and classical metadata alike.
- [Optimal rates](../science/optimal_rate.md) and [CSS construction](../science/css_construction.md): see the representative-pattern protocol, rate limits and an explicit family of data encoders.
- [Five-qubit example](../science/five_qubit_flag_memory.md) and [decagon theorem](../science/decagon_optimum.md) show how the arrival time of a syndrome changes the best use of one flag qubit.
- [Science index](../science/README.md): enter the full scientific account.

For M30 continue to the [weak measurement experiment](../science/noisy_pair.md). Distinguish an early outcome from a report of the storage noise. Check how the two differently weighted residuals contribute to the score.
