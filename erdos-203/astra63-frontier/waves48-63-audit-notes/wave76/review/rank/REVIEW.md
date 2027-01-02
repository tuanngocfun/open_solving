# Wave 76 independent T02/T03 review

**Scoped PASS; global HOLD.** Both original scripts executed live with the clean pinned Wave 75 checkout `6f0d55236d40769fbd259e2c689ec99a5e0363c3`, Python -B -O, exit 0. These are exact algebraic checks for the stated finite candidates and centering theorem; they are not a complete support census or a solution of Erdős #203.

## T02: repaired 42 listed M2 candidates and one M3

- Trial primality 36/36 distinct primes (35 M2 + q=35837; max 25,120,079,551,667; max trial cutoff 5,011,993).
- 42/42 listed M2 checked, 17 rejected by weight-4 projective constraints and 25 by weight-6 (50 projective points).
- Known M3 `(3,11,10,2), q=35837, m=27245`, nullities 1,1, then zero, failures (4,6,4), recovered.
- Independent brute-force projective quadratic root solver cross-check exhausts 15,788 nonzero coefficient triples over 7 small fields q=3,5,7,11,13,17,19, including degenerate linear and infinity cases; two identically zero constraints correctly rejected. Live output matches the exact 42 unique candidate keys in the prior log and all 50 projective points/17+25 partition.

The polynomial remainder proof needs the hypothesis of distinct roots: covering A×B forces `P_C(X+Y)P_D(X+mY)` to vanish in the quotient by `P_A(X),P_B(Y)`. With q>max(t), independent translations center A and B, and rank of weight-1 CD forces the other first coefficients zero. Weight w has homogeneous grading with each coefficient of index i assigned weight i. For M2, the weight-2 kernel has dimension two; full active-column rank thereafter makes all odd weights zero and all even weight solutions homogeneous of degree w/2 in the two kernel coordinates. Nonzero kernel vectors can therefore be scaled to projective representatives without requiring a square-root scaling. Incompatibility of an exact nonzero projective point at weights 4/6 rules out every vector on that projective ray. The origin also cannot yield a proper set: full-rank induction forces all coefficients zero, leaving pure monomials. For the M3 case, weight-4 obstruction is homogeneous c*t², so t=0, and then weight-6 obstruction c'*s² forces s=0. Full rank thereafter again forces monomials. Scope is necessary local algebra only.

**Remaining gaps**:
1. Input data are the 42 keys parsed from the historical W75 `m2_only.log`, not a newly enumerated all-61 M1..M6 candidate universe. No all-characteristic completeness or treatment of every exceptional slope, generic common factor, or v2=v3=0 is supplied by this tracker.
2. Direct T02 checker confirms SHA of W67 primitive script but not SHA of its actual candidate input `wave75/review/rank/m2_only.log` (observed SHA-256 `b203ef93dcd1032003889e5c641141689c7fd12909d5344e034adb9984b12983`). That log is also absent from the 64 external pin list despite the script relying on it. The pinned clean Git HEAD and observed authentic clone protect this run; a portable fail-closed input certificate should pin the actual log or, better, include machine-readable exact candidate-key manifest and compare exact sets. Parser deduplicates candidate rows by set and requires counts; no explicit exact shape universe/slope range is asserted. It checks the actual keys here, not completeness of a generic claim.
3. Gate T02 semantic markers only require generic substrings `35837` and `ELIMINATED`; use final exact `PASS_ALL m2=42/42 m2_primes=35/35 known_m3=1/1` plus exact key ledger. Current script itself enforces counts at end and exits nonzero on exceptions; this weak marker alone does not refute the actual replay.

## T03: centering for all canonical shapes

Live original: 61 shapes, 41 distinct boundary pairs (16 trivial full diagonal, 25 nonempty Cauchy-Davenport exclusions, with 8 overlaps separately counted; 51 variable incidences is not number of distinct pairs). For q=max(t), if c=q then the diagonal family covers automatically. If a=q or b=q and c,d<q, Cauchy-Davenport on the two nonempty complements (and invertible nonzero slope difference) creates a bad x or y set of size at least q-a+1 or q-b+1, hence intersects the other set. This excludes all 25 proper nonempty boundary cases, separate from trivial full diagonal. q<max(t) is impossible for distinct sets.

Independently implemented direct binomial coefficient polynomials and 61 Sylvester determinants via Bareiss, exact trial factoring and brute-force modular roots. All 61 resultants nonzero, eight large >140 bits, max 284 bits. Every prime factor of the resultants is small (all fully stripped by trial primes ≤101); the 61 incidences of q>max are precisely primes 13,17,19. Brute force over each F_q except 0,1 finds no common root. Direct content checks confirm K0 content prime set {2,3,7,11,13,17} and CD determinant content primes {2,5,7,11,13,17}, all per-row ≤max. This explicitly validates an implicit premise: stripping K0 content loses no proper q because the exact coefficients are products of binomial coefficients with prime factors ≤c,d. Stripping m and m−1 loses no admissible slope. Nonzero integer resultant with all factors certified implies no common finite roots at any proper q outside those prime factors, regardless of degree drops. Therefore the K0=0 ⇒ rank(CD)=2 proper-q centering theorem is fully justified for all 61 shapes/slope m≠0,1. The W73 historical 511-root tally is additionally reproduced, but its candidate list is not needed for this theorem.

**Governance:** retain PR #2 HOLD and Issue #4 OPEN. The finite/proper centering and explicit 42+1 exclusions should be preserved, not extrapolated to a completed H3 support argument or global bridge.

## Reproduction

Run original scripts with `ERDOS_REPO_DIR` set to the pinned checkout. For independent audits:

```sh
python -B -O check_centering_independent.py
python -B -O check_rank_projective.py /path/to/w76_t02_repaired_rank_and_42m2.py /path/to/wave75/review/rank/m2_only.log t02-live.log
```

Outputs: `t02-live.log`, `t03-live.log`, `centering-independent.log`, `projective-independent.log`.

## New independent finite support census for M2 (additional result, not in W76 archive)

For each of 61 shapes, build the exact ordinary-weight-2 remainder matrix (3×4, every column active): the A/B columns are negative binomial coefficient polynomials only when the relevant incoming degree reaches a/b respectively; C/D columns are the direct degree-reduced coefficients. Let F=K0 and H_j the four 3×3 minors. M2 nullity ≥2 iff all H_j vanish. For m∉{0,1,−1}, remove those linear factors from F and every nonzero H_j over ZZ[m]; this loses no admissible modular roots. Across 61 shapes, direct QQ gcd(F,H1,...,H4) after removing only 0,1 is constant for 57; four shapes have common factor m+1, namely (11,11,17,3), (11,11,15,5), (11,11,13,7), (11,11,11,9). After removing −1 too, every gcd is constant. For each shape compute nonzero exact R=gcd_j |Res(F,H_j)|, allowing some individual resultants to be zero. Every common finite modular root must have q|R; this follows from the integer-coefficient resultant identity and does not need a leading-degree assumption. Keep integer contents (do not primitive-normalize). Factor R completely, check product and trial primality of every factor. Across 61 shapes this yields 56 distinct prime factors and 140 (shape,q) incidences with q>max(t). At each such prime, compute exact common gcd modulo q and extract all Fq-rational roots by gcd with m^q−m. Verify each retained root against the **unstripped** F and all unstripped minors.

**75/75** genuine proper finite keys in this scoped M2 rank≤2 universe, all 42 Wave76 T02 keys and 33 additional. The exact census and proof are in `m2_support_complete.py` + `m2-support-complete.log`, with machine-readable `m2-support-ledger.json`. This is not an all-weights support census: M2 rank 3 and singular at a later weight is a different branch; m=−1 remains excluded, boundary q=max handled separately in T03.

The 33 additional keys were independently profiled through every weight up to max(t), using pinned exact W67 ordinary-remainder primitives:
- 11 more eliminated by full higher rank (53 total in scoped M2 universe). Weight-4 no projective restrictions satisfied or weight-6 failure at all projective roots.
- 12 have extra higher-weight nullities. Four match the known local half-slope surviving configurations at q=17,19; eight remain unclassified by this checker.
- 10 have full higher rank with surviving projective rays. Exhaustively enumerated every nonzero scale on every surviving ray, solved every coefficient exactly, ensured each monic polynomial had precisely the required number of distinct roots in F_q, then directly checked the full A×B cover condition. **All ten keys have actual normalized local covers, 245 in total.** The recovered covers are local only and neither constitute a global covering system nor refute Erdős #203. One explicit witness per key, exact counts and scale-check totals are recorded in the ledger. The ray/scale representation is unique for each nonzero kernel vector.

The four covered higher-nullity keys rely on pinned earlier W67 local enumeration; the current profile does not independently enumerate those covers. All further higher-weight support, m=−1 exceptional branch and global bridge remain OPEN. This result demonstrates why local algebra cannot justify global closure. Retain these exact finite diagnostics for the next wave.

Additional reproduction:
```sh
python -B -O m2_support_diagnostic.py
python -B -O m2_support_complete.py /path/to/wave75/review/rank/m2_only.log
python -B -O check_m2_additional_profiles.py m2-support-complete.log /path/to/wave67/review/derived-h3/check_large_q_remainders.py /path/to/w76_t02_repaired_rank_and_42m2.py
python -B -O check_split_survivors.py m2-additional-profiles.log /path/to/wave67/review/derived-h3/check_large_q_remainders.py
```
