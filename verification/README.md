# Verification

Python 3.10 or later; standard library only. Run from the repository root:

```bash
python3 verification/run_all.py
```

The suite runs [exact finite-field checks](verify_singleton_metadata.py), compares the output with the [committed reference](expected.txt), checks local reader links and all 30 stable milestone IDs.

| Parameters (n,t,q) | Result checked |
|---|---|
| (4,1,5) | Exact syndrome bijections, full-error Choi orthogonality, selected classical partition fidelities 7/25, 13/25, 19/25, 1. |
| (6,2,7) | Exact overlap counts; 15 possible replacement patterns, full-error Choi orthogonality. |
| (5,2,5) | Nonorthogonal cross-pattern regime: full Gram off-diagonal squared norm 720; the overlap term bounds selected partition fidelities. |

A syndrome and stabilizer quotient label are computed with modular arithmetic. Choi overlap tests are exact for these CSS instances because the quotient identifies the same normalized Choi ray up to phase. The score is the probability of correctly inverting the logical error with the best syndrome-conditioned correction for the chosen partition. The selected partitions and tests do not claim numerical optimization over arbitrary quantum flags. See [the converse](../science/metadata_converse.md) for the general joint CPTP recovery proof.

The examples use known Reed–Solomon CSS stabilizers. The analytical decoder trace budget and Gram estimates do not require a stabilizer encoder. These calculations check examples, not the general proof.
