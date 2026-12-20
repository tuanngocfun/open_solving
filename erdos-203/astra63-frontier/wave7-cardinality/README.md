# Erdős #203: Wave 7 cardinality replay

This folder records the exact arithmetic for the **2,400-prime budget** in the finite periodic pure / noncube hybrid model of [the pinned v9 manuscript](https://github.com/tuanngocfun/open_solving/tree/a199917f681b88b694f44e266bd4d7fb02974ae7/erdos-203/preprint). It does not resolve Erdős Problem #203. In particular, prime factors whose identities vary with the exponent pair are not covered by the model.

## What is checked

- The finite calculation checks 576 normalized phase keys at each occupancy (k = 0, …, 49): 28,800 distinct cases.
- The largest upper charge is `999989922102296149 / 10^18`, at phase 299, occupancy 29, split `(28,161,2182)`, strictly less than one.
- The two preserved producer ledgers under `evidence/` are reports, not substitutes for a fresh arithmetic replay. Only machine-specific path fields were removed.
- [The slot-49 extension](notes/SLOT49.md) handles all higher occupancies with the same caps and fewer chargeable slots. Its local and tail comparisons are replayable separately. Combined with the direct strict bound, this excludes covers with at most 2,400 distinct fixed primes in the stated model.

The bundled verifier recomputes charges against a pinned census and tail profile. It **does not** re-factor the census or establish those tail bounds by itself. A partial replay does not certify all low-occupancy cases; a full low-occupancy replay does not by itself certify the high-occupancy bridge.

## Run

Use Python 3 with NumPy (tested with Python 3.12 in the audit), Bash, and the dependencies supplied here. No LP solver or network access is used by replay. Run from any working directory:

```sh
bash path/to/wave7-cardinality/replay.sh evidence
bash path/to/wave7-cardinality/replay.sh binding
bash path/to/wave7-cardinality/replay.sh bridge
bash path/to/wave7-cardinality/replay.sh full /tmp/erdos203-replay
```

The first command validates the stored shard ledgers and is fast. The second recomputes all 50 occupancies for the binding phase and independently brute-forces its budget split inside the verifier. The last reconstructs the entire low-occupancy calculation, exhaustively checks selected budget splits, and rejects missing or inconsistent output. It may take several minutes. The main certificate is `certificates/noncube_occ_2401_manifest.json` (original SHA-256 `154f35867edb9d6f09e5349f54a239982ddd33a3bb9394727a834e5e7266df0e`).

## What stays separate

The cube `e_p <= 100,000` / twelfth overlap replay repeats the previous numeric bound and is not a new theorem. The earlier bounded-index diagnostic of 2,232 primes is weaker than the 2,401 target in the same model. The exact-fibre experiment did not justify subtracting products of marginal weights; the algebraic obstruction and next test are in [Research notes](notes/NEXT.md). The uncompiled Lean specification is not a formal verification of this certificate.
