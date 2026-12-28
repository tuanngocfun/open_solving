# Wave 67 — independent review

**HOLD.** See [independent verdict](review/VERDICT.md) and [council verdict](review/derived-council/COUNCIL_VERDICT.md). The ten pinned local cases are independently classified; the general theorem is still open.

- [Original source snapshot](source/README.md) — 26 physical text files; source checksums describe the submitted ZIP.
- [Local H3 direct geometry](review/derived-h3/README.md)
- [Complement duality and half-slope local construction](review/derived-symbolic/README.md)
- [ECPP and genuine cache schema](review/derived-ecpp/README.md)
- [Exact finite replay and countermodels](review/derived-finite/FINITE_AUDIT.md)
- [Producer parser fixes](review/derived-producers/README.md)
- [W64 source provenance](provenance-w64/README.md)

From `source/`, run `sha256sum -c SHA256SUMS.txt`; from `review/`, run `sha256sum -c REVIEW_SHA256SUMS.txt`; from `provenance-w64/`, check `SELECTED_SHA256SUMS.txt`. These are byte-integrity checks, not substitutes for the exact semantic tests.
