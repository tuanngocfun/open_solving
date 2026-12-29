# W83 T06 independent canonical review

**Scoped PASS**, not global noncovering. Live source invocation on clean pinned checkout `035e23d5e6073bad03737d4460c7500e370c69a0` returned exit 0, 13/13 checks true, 13,758 ms (T03 8,158 ms; T04 4,648 ms). Separate pinned alternative computations also completed with exit zero and actual numerical agreement; no source edits.

## Independent results

* Direct finite-field binomial-coefficient sums and Gaussian elimination check 75 M2 keys, every rank exactly two, and 112 unique M3 roots, every active nullity exactly one.
* Independent SymPy quotient-field W4–W11 recurrence checks seven characteristic-zero factors, reproducing all six elimination weights: (3,11,8,4) W6; (3,11,7,5) W7; (3,11,6,6) W8; (4,11,9,4), (4,11,8,5), (4,11,7,6) W6. Sole generic rank-three survivor (8,11,13,4), m=-1, matches actual integer cover 88/88.
* Alternate recursive factor proof recomputes all 57 products, 92 prime roots, 117 total nodes, four roots >=2^64, all proper denominator residuals=1. It additionally reconstructs and deterministically checks three small generic factors: 3893=17*229, 126619=127*997, and 6531666539 prime. The canonical M2 live replay reports 77-bit maximal cubic resultant, 56 distinct factor primes and largest 25120079551667.
* T06's small-node primality helper is invoked only for n<2^64, for which the tested bases are deterministic; large nodes prove primality with a full recursively certified n-1 product and per-prime Fermat/GCD witnesses. Do not mix the 92-root M3 certificate census with the 90-root T09 census.

## Limits

Character-zero 62/63 rank-three irreducible-factor strata excluded are **nonzero-v2** only (normalization t=1 over the algebraic closure by scaling with a square root). W81 T03 handles the separate v2=0, v3!=0 branch in 61 canonical beta=11 shapes with legal proper-prime slopes. It does not handle v2=v3=0. Four generic rank-two strata are separate. The earlier pinned W80 W4 proof establishes the 56 generic exclusions; T06 reads its ledger rather than reconstructing all 56 certificates. B tail not needed in W4–W11 because b=11; extending the recurrence beyond W11 would require reciprocal B tail. General M2 rank-equivalence requires q>max(a+1,b+1,c,d); canonical proper-prime condition automatically suffices since a<=11,b=11. The constant characteristic-zero elimination is not a finite-field specialization claim without exception handling. The standalone certificates use default JSON parsing; archive-integrity preflight is required to bind them to the checked originals.

T06 adds regression assurance but no new global result, actual-prime labeling, simultaneous CRT compatibility, or unrestricted lifting. Issue #4 OPEN and PR HOLD.

## Reproduction

Use a separate clean pinned checkout and an output directory not in the repository:

```sh
export ERDOS_REPO_DIR=/path/to/pinned/open_solving
export PYTHONWARNINGS=ignore::DeprecationWarning
b="$ERDOS_REPO_DIR/erdos-203/astra63-frontier/waves48-63-audit-notes"
python3 -B -O /path/to/w83/source/w83_t06_canonical_m3_m2_regression.py --repo "$ERDOS_REPO_DIR" --out t06_live.json
python3 -B "$b/wave81/review/m3m2/direct_rank.py" > direct_rank.json
python3 -B "$b/wave81/review/council/w56_char0_w11.py" "$b/wave81/source/w81_t02_w4_7strata_and_w5w6_attack.py" > char0_sympy.json
python3 -B "$b/wave80/review/council/check_m3_certs.py" > m3_cert_peer.jsonl
```

Peer scripts above were executed **without** optimization, to preserve any peer assertions. Live artifacts and recomputed consistency summary are included.
