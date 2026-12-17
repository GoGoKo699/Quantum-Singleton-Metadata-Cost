# Verification

Python 3.10 or later; standard library only. Run from the repository root:

```bash
python3 verification/run_all.py
```

The suite runs [exact finite-field checks](verify_singleton_metadata.py), compares its output with the [committed reference](expected.txt), runs the exact five-qubit enumeration and binary certificate, checks local reader links and all 30 stable milestone IDs.

| Parameters (n,t,q) | Result checked |
|---|---|
| (4,1,5) | Exact syndrome bijections, full-error Choi orthogonality, selected classical partition fidelities 7/25, 13/25, 19/25, 1. |
| (6,2,7) | Exact overlap counts; 15 possible replacement patterns, full-error Choi orthogonality. |
| (5,2,5) | Nonorthogonal cross-pattern regime: full Gram off-diagonal squared norm 720; the overlap term bounds selected partition fidelities. |

A syndrome and stabilizer quotient label are computed with modular arithmetic. Choi overlap tests are exact for these CSS instances because the quotient identifies the same normalized Choi ray up to phase. The score is the probability of correctly inverting the logical error with the best syndrome-conditioned correction for the chosen partition. The selected partitions and tests do not claim numerical optimization over arbitrary quantum flags. See [the converse](../science/metadata_converse.md) for the general joint CPTP recovery proof.

The examples use known Reed–Solomon CSS stabilizers. The analytical decoder trace budget and Gram estimates do not require a stabilizer encoder. These calculations check examples, not the general proof.

## Five-qubit flag memory

The [exact enumeration](verify_singleton_sister.py) checks all 160 pair–Pauli cases, a bijection onto the 16 syndromes for each pair, the five repeated nonzero-syndrome partitions, the optimal early binary tagging, the specified decagon encoding's binary score and the exact dual feasibility and inactive-hypothesis slacks for arbitrary recovery at that encoding. The general early-POVM reduction uses the Frenkel–Weiner signalling theorem. The [exact binary certificate](certify_binary_flag_optimum.py) covers every binary decision choice pattern over the five nontrivial syndrome partitions (including skipping a binary measurement), verifies rational dual bounds and the algebraic golden-orbit optimum. These programs and the [global-bound matrix check](verify_global_flag_bound.py) use only the standard library and run as part of the default suite.

An optional [continuous search](verify_joint_flag_optimization.py) with NumPy and SciPy jointly optimizes all ten Bloch states, solving the unrestricted syndrome discrimination problem at each step. To reproduce the multistart exploration from the repository root:

```bash
python3 verification/verify_joint_flag_optimization.py --starts 100 --seed 730127
```

This search reports the best fidelity found and the numbers of nonzero effective effects. It is not a global certificate. The analytical global upper bound, separate from the exact binary result, is stated in the [shared proof](../science/five_qubit_flag_memory.md).
