# Wave 73 cofactor peeling independent review

## Mathematical scope

Let the current pool be a finite family of primitive log-pair congruences modulo e, with independently choosable intercepts. Fix a prime r with maximal r-adic exponent s in the current pool, and let H contain every record attaining s. In a hypothetical inclusion-minimal covering subset containing any member of H, the subgroup H' of its members attaining s (now also the maximal exponent for that subset) has |H'| ≤ |H|. Keep x,y fixed modulo L/r (where L is the subset's period) and vary their last r-adic digits. If the smaller-depth congruences miss the point, they miss its full r×r fiber. Every top-depth congruence is either absent or a line of r points, with primitive normal, represented modulo r. Hence if |H'|<r the fiber cannot be covered; if |H'|=r it cannot be covered unless all directions agree (any two nonparallel lines meet, reducing the union strictly below r²). Therefore removing all H when |H|<r or when |H|=r with unlike directions never removes a possible inclusion-minimal full cover. Simultaneous deletion across witness primes is safe because each independently excludes every member from every such subset.

The normal ratio log(3)/log(2) mod r can be recovered from a=2^(e/r) and b=3^(e/r) in F_p. If a=1, b≠1 and direction is infinity; otherwise find k mod r with a^k=b. No arbitrary generator choice matters for this ratio.

The additional proposed Jamison/Brouwer–Schrijver condition |H|<2r−1 and largest parallel multiplicity<r is **not** a valid peeling theorem in this form. The r+1 distinct projective directions through a fixed point cover all F_r², each with multiplicity 1; for every r≥3, r+1<2r−1. Thus the diagnostic cannot be labelled "peelable" without further constraints on intercepts/directions. This does not affect the independently proved exact |H|=r algorithm.

## Live Pool A reproduction

Compile the pinned Wave72 independent census and run it (50M, output H rows). Then run:

    python3 -B -O verify_pool_a.py HITS W73_SUMMARY_JSON

The attached log matches all six q initial counts, old count-only survivor counts and round counts, exact-direction survivor counts and round counts, and exact charge floors (1e18 integer lower/upper brackets before certification at 1e9). q13 is completely peeled from the restricted pool, as are q17 and q19. Other slope/depth or above-cutoff primes are absent from this obstruction. Unlike arithmetic-only submitted summary checker, the derived verifier performs projective comparisons.

## Mixed depth

The independently implemented C++ verifier reconstructs all joint order records p≤50M (3,001,132 primes p>3). Pool B first includes all depth-one q|e,q²∤e records plus the depth-two G1/G2 hit records; Pool C also includes all depth-zero q∤e records. It recomputes actual group maximal valuations and directions before each removal round. No supplied counts are used. The final columns represent d0,d1,d2 survivors and rigorous charge floors at scale 1e9, obtained by integer bracketing at scale 1e18; d0,d1,d2 charges have weights 1/e,q/e,q²/e respectively. They are capacity sums, not evidence of an actual globally compatible cover. Compare results to the submitted JSON, whose mixed-pool floor labels are not all exact. The depth-one totals above 2 cannot alone establish actual compatibility or coverage.

Build with `g++ -std=c++17 -O3 verify_mixed_pools.cpp -o mixed` and run `./mixed`. The census code and verifier are finite only; no claims about unconstrained or even above-50M support follow. The supplied package has no executable mixed-pool producer; included checker verifies only recorded summary monotonicities. Treat unexecuted claims (e.g. precise small-r mechanism count or diagnostic candidate counts) as unverified until independently reproduced.

## Final independent replay result

**Mixed B/C survivor counts: 12/12 PASS.** Integer charge floors: 5/12 match, 7/12 differ from their submitted values. Corrected source values in `mixed_floor_corrections.json`; complete integer log in `mixed_exact.log`. The six values for q5/q7/q11 appear rounded at 1e6 rather than floored at 1e9 (some exceed exact values); q19 B is off by one. Do not use the inaccurate fields as certified floors. On the separately certified depth-one charges, Pool B range is [1.585327255, 2.575318021] and Pool C range is [1.779591907, 2.740916906] at 1e9 precision; hence the submitted statement that surviving depth-one charge exceeds 2.0 across all q (2.06–2.74) is false. This is a reporting/semantics error, not a counterexample to the peeling lemma. The q13/q17/q19 exact Pool A eliminations and B/C resurrection counts remain verified for the finite specified pools.
