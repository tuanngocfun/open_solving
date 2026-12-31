# Wave 94 independent fresh-verifier audit

## Verdict

**Partial pass; HOLD as a general certificate gate.** The zero-tail repair is real, and the native GMP GCD-only entrypoint correctly rejects the old malformed cases. The residual-bound function still accepts numerically incorrect upper bounds even with the *real* residual cofactor. No new period is certified by these probes.

## Independent replay

Run `PYTHONPATH=PATH_TO_GMPY2 python -BO fresh94.py PATH_TO_W94_SOURCE`. The companion JSON log was obtained with native gmpy2 installed. Independent oracle calculates full Python integer GCD, factors by trial division, and brute-searches the first simultaneous modular exponent (not the target's order reduction).

- All 128 periods `L=1..128`: correct GCD accepted, GCD+1 rejected. Both routes in verifier were native GMP.
- All 70 nonempty complete factor sets: accepted with correct raw mass, including 10 periods with repeated prime powers (stripping all powers correctly).
- All 38 incomplete factor sets (of originally at least two distinct primes), 70 duplicate-factor sets and 70 forged mass probes rejected.
- All 58 empty factor lists for `G=1` rejected; this is conservative but excludes trivial mathematically valid zero-mass cases. Support empty list iff exact GCD is 1 and exact mass is zero if a general verifier is intended.
- CLI genuine small `L=12` passes; wrong GCD, wrong modulus, reversed bases, duplicate periods, backtracking period order, internal empty row, leading zero and mixed mode rejected. An off-cohort `L=1` passes GCD replay with printed pinned commit constant, **explicitly scoped GCD-only**, not a certificate/census attestation. 4500-digit decimal crashes with ValueError outside structured failure; return nonzero remains fail closed, but machine-readable contract is missing.

## P0: residual arithmetic is not bound to the factorization or a proven upper bound

`w94_fresh_verifier.py:364–430`, function `verify_residual_fraction_bound`, multiplies caller-supplied bin integers and computes the caller-supplied counts divided by caller-supplied orders. It does not run the exact GCD/known-factor stripping route, compute the known mass, check bin order consistency or certify multiplicity/count upper bounds. Hash updates do not cure this.

The independent exact oracle at `L=12` gives:

- `G = gcd(2^12-1,3^12-1) = 455 = 5*7*13`.
- Joint orders are 4, 6, 12 respectively.
- For known prime 5, the known mass is 1/4 and the real residual 91 gives residual mass 1/6 + 1/12 = 1/4. The true complete raw mass is 1/2.

| Call arguments after L=12 | Reported total | Verdict |
| --- | --- | --- |
| `91, [(6,1,7),(12,1,13)], 1,4, 1,4` | 1/2 | Correct PASS |
| `91, [(12,1,91)], 1,12, 1,4` | 1/3 | **Incorrect PASS** |
| `91, [(6,1,7),(12,1,13)], 1,4, 1,999999` | 1000003/3999996 | **Incorrect PASS** |
| `997, [(12,1,997)], 1,12, 1,999999` | 333337/3999996 | **Incorrect PASS** |
| `91, [(12,1,91)], 1,12, 1,999999` | 333337/3999996 | **Incorrect PASS** |
| `455, [(12,1,455)], 1,12, 1,999999` | 333337/3999996 | **Incorrect PASS** |
| `91, [(6,1,7)], 1,6, 1,4` | none | Correct rejection |

The bin-product equality is necessary but not sufficient. The input R=997 is not even a divisor of G. The first counterexample uses actual R, actual known mass, exact strict rational arithmetic and pairwise coprimality (vacuously for one bin), yet understates the residual mass. It is unnecessary to find a globally nonexcluded period in order to disprove the claimed validity of this bound.

Repair: require the verifier to recompute full and modular GCD and strip a validated unique known-prime list, recomputing known mass. Require complete residual factors and check exact joint order/count for each, or furnish a separately verified conservative count/lower-order theorem for each composite bin, with all residues accounted for. Then recompute exact sum and require strict inequality. Do not accept general-gate promotion from this function in current form. A new API that binds mandatory evidence rather than trusting its callers is warranted; if keeping an arithmetic-only helper, explicitly call it such and never accept it as proof by itself.

## Scope

The 128 small-period oracles validate implementation behavior, not the previously claimed 8 large-period certificates. They do not change the 160/557 independently certified cohort or historical 748. The GCD-only entrypoint is appropriately scoped but must not be reinterpreted as a general cohort certificate. Issue #3 and Batch 1B remain on HOLD.
