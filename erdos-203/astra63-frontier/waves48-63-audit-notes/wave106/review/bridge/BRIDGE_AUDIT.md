# Track 5: reciprocal-moment countermodel

**Verdict: PASS as a modular-only obstruction; not a proof of any H3 arithmetic transfer. Issue #4 stays OPEN.**

Stock `w106_h3_reciprocal_countermodel.py` actually ran under both `python3 -B` and `python3 -BO`; JSON files compare byte-for-byte. Independent weighted enumeration uses unordered residue pairs (weights 1 or 2), not source denominator quadruple loops. For p=11 it recovers exactly 910 A1 hits / 10,000, 720 nontrivial ordered quadruples, individual zero counts r=2,3,4,5 of 0,80,40,200 and joint counts all zero. General first-moment count is (p-1)^2+(p-1)(p-2)^2. Newton's identities show an equal first and second power sum fixes the multiset of two residues over any odd field; this is a rigorous size-two conclusion. The independent oracle ran on thirteen odd primes (3 to 43), with both flags producing byte-identical output.

For any prime p and nonzero primitive element g generating the multiplicative group, sum over all x in F_p* of x^{-r} is a geometric series; it equals 0 unless p-1 divides r, where it equals -1. Thus H_{10,r} = 0 mod 11 for 1<=r<=9, but H_{10,10} = -1 mod 11. Every H_{10,r} is strictly positive over Q. This is a correct example of modular vanishing that is not rational vanishing. Display floats in stock script are rounded presentation only, not used in proof.

**New stronger balanced counterexample (abstract, not a realizable H3 cover):** in F_p*, square and nonsquare cosets have equal cardinality h=(p-1)/2. Their power sums agree (both zero) for r=1,...,h-1 and differ at r=h since the sums are h and -h. Their denominator sets are the inverse residue sets. For p=23 these are disjoint sets of 11 denominators each, agreeing for first 10 reciprocal moments modulo 23, with rational first-moment difference 9508453/5173168. This addresses a potential objection that the original full-support H10 model compared positive support to zero rather than two equal-sized supports. All thirteen prime examples independently verified; power-sum checks through 2(p-1) also reproduce the full harmonic identity.

**Sufficient bounded bridge:** for distinct multisets of equal size s<p, Newton's identities reconstruct all elementary symmetric polynomials from the first s power sums, because k=1,...,s are invertible mod p. For arbitrary signed residue multiplicities, first t moments on t distinct nonzero support residues give an invertible scaled Vandermonde matrix over F_p; modular coefficients must vanish. To conclude integer multiplicities vanish needs a coefficient bound <p in absolute value (or an independent exact arithmetic result). Moreover residue equality is not equality of integer denominators without an injection/bound on reduction. Exhaustively tested all 5,194 proper nonempty subsets across p=3,5,7,11,13; signatures of the first s moments are distinct within each fixed s. This suggests a precise algebraic alternative to a loose global moment-transfer assertion, but the assumptions must be proved for actual H3 families.

**Limit:** neither full-support nor equal-cardinality coset examples satisfy all H3 cover or row-transfer hypotheses by construction. They disprove *unrestricted finite-prefix modular-to-rational inference*, not an H3-specific theorem with bounded support, arithmetic reconstruction or additional constraints. Conversely the new finite H3 eliminations do not resolve every survivor or prove such bounds. No governance change.

## Reproduce
```sh
python3 -B independent_oracle.py > independent_B.json
python3 -BO independent_oracle.py > independent_BO.json
cmp independent_B.json independent_BO.json
```
