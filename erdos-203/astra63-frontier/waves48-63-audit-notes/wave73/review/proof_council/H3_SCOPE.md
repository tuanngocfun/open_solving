# H3 support council: arithmetic verified, proof scope still open

The Wave73 ledger reconstructs every one of the 48 characteristic-zero H3
factors outside K0 enumerated by the SHA-pinned Wave65 producer, and the
derived replay checks the actual factor-input integers, labels and support
union. Prime certificates establish the primality of the 170 selected moduli.
The finite-field root check establishes all admissible roots of the given
H3 factors **at those moduli**.

## R4 residual handling

In the Wave65 producer, after forming the gcd R4 of augmented-resultant
integers, the loop removes small prime factors and records them, then adds a
residual recognized as prime. A remaining composite cofactor is deliberately
not fully factored. Instead the producer derives separate candidate supports
for the nonzero-v3 branch (W5, with u3 rank exceptions) and the zero-v3 branch
(W6, with rank/denominator exceptions), and takes their lcm (union of supports).
Where the applicable W6 reduction is unavailable, it retains the full residual.
The Wave73 factor ledger has an R4 cofactor field retaining this distinction.

Thus “0 uncertified primes” means no uncertified primes among the 170 selected
candidate moduli. It does not mean that every prime divisor of each raw R4
resultant was enumerated or proved prime. It is the necessity of the higher
weight branch constraints, not factor arithmetic, that authorizes discarding
the remaining factors of R4.

## Required independent mathematical proof

- Derive the normal forms and necessary W4/W5/W6 identities from the original
  cover problem for all applicable branches, including the active-column
  thresholds and distinct-factor constraints.
- Justify primitive-vector specialization, rank exceptions, determinant
  clearing, and the union/intersection direction for each residual branch.
- Handle projective boundary and any characteristic-p-only rank drops outside
  the characteristic-zero H3 factors, or point to a genuinely complete
  independent certificate handling them separately.
- Local root completeness is not the same as classifying every local cover
  at each root, nor does local exclusion independently establish global
  prime/cofactor compatibility.

**Verdict:** approve the scoped arithmetic ledger and prime/root certificate
results; retain Issue #4 OPEN and PR #2 HOLD for a theorem-level release.
