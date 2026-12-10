# Erdős problem 203 on finite exponent squares

The main results are the ten exact least multipliers in `square_minima` and the uniform exclusion `beyond_million`. The original existence question remains open.

## Reproduce

Run these commands in this directory. The Lean project uses the bundled standard library. The toolchain pin selects Lean 4.19.0 with elan. Python needs version 3.8 or later. The PDF was built with Tectonic 0.15.0.

```sh
lake build
python3 check.py
tectonic square.tex
```

Lean checks that the divisor search is equivalent to factorization into two integers at least two. It uses `native_decide` for finite computations. The build prints the axiom dependencies, including `Lean.ofReduceBool`, which trusts compiled evaluation. Python provides an independent exact sieve for all ten minima and the empty radius-ten search through one million. Its last output entry, `None`, means no candidate in the searched range.

The compiled paper is [square.pdf](square.pdf). [SUBMISSION.md](SUBMISSION.md) contains the form fields, author-review draft and self-contained checker.

## Covering systems

The [preprint PDF](preprint/Erdos203_Preprint_v3_ORCID.pdf) brings together the
structural and quantitative results. See the [LaTeX source and replay guide](preprint/README.md)
for the pinned proof commits and reproduction instructions.

The [updated manuscript](binomial-hybrids/paper.pdf) and [exact replays](combined-screen/README.md)
give a 1,200-prime lower bound for pure and Theorem-4 hybrid covers without
an order cap, the pure order-35,000 exclusion, and the bounded 53-smooth
pure exclusion. These do **not** settle Erdős #203. The
[covering-system submission draft](SUBMISSION_COVERING.md) is separate
from the finite-square submission above.

The proof of the bounded-witness criterion is in `Arithmetic.lean` under `bounded_iff_global`. The numerical statements are in `Square.lean`.

Research follow-up: [Neon re-audit and 47-smooth pilot](combined-screen/notes/NEON_REAUDIT.md). The direction census is reproducible. The [47-smooth proof candidate](combined-screen/notes/SMOOTH_47_CANDIDATE.md) passes its arithmetic replay; Neon reported an independent re-audit, but no 47-smooth site verdict exists. The [53-smooth census](combined-screen/notes/SMOOTH_53_CENSUS.md) is historical; the separate [mod-36 certificate](combined-screen/notes/SMOOTH_53_MOD36.md) establishes the bounded exclusion.
