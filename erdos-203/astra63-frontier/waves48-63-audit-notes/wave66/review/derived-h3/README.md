# Independent H3 audit: mathematical correction, not an Erdős #203 proof

**HOLD #4 and default-branch merge.** The supplied Wave66 archive accurately describes a restricted coefficient-system calculation, but its active-slot truncation is not a valid geometric exclusion. This audit reproduces a previously published exact local cover that demonstrates the error, replaces that recurrence in a limited independent check, and derives strong necessary filters directly from the distinct-set sharp-grid model. No global covering theorem results.

## P0: A/B Lagrange moments are not finite monic coefficients

For a finite set A of distinct offsets of size a, let A(X) be its monic root polynomial. Define h_A(j) for j >= 0 by the direct sum

    h_A(j) = sum over x in A of x^(a-1+j) / A'(x).

The elementary partial-fraction identity gives

    sum_{j >= 0} h_A(j) z^j = 1 / prod_{x in A}(1-xz).

Thus the moment vector for A and B comprises *complete homogeneous* coefficients. They can remain nonzero beyond degree a or b. Only the ordinary signed elementary coefficients of the C and D polynomials vanish above degrees c and d. In the Wave64/Wave65 and Wave66 active-slot solvers, the rule treating all four coordinates as zero when the listed degree is below the weight is wrong for A/B. The rule is also inappropriate in symbolic claims if used there to eliminate such A/B moments.

Concrete counterexample from the archived Wave62 O1(q) family (not newly claimed as a construction):

    q=13, m=2, (a,b,c,d)=(4,11,7,6)
    A={1,2,11,12}
    B=F13 minus {6,7}
    C={0,1,2,6,7,11,12}
    D={4,5,6,7,8,9}.

For every (x,y) in A×B, x+y belongs to C or x+2y belongs to D. This is the same Row4, q13, m2 pair included among the ten W64 higher-weight claimed eliminations. All four first coefficients are zero. The second vector is (5,3,11,1) and the sixth is (7,0,12,4), with A6=7 although a=4. An independent exact stdlib computation checks the Lagrange identity at 32 values, every coupled moment equation at weights 1..15, and finds no solution among 2,197 completions with A6 artificially set to zero and the other three coordinates varied. This directly refutes interpreting the earlier W6 elimination as an exclusion of actual geometric covers.

The Wave66 nonzero-v2 BFS also normalizes each projective seed as though every square class could be scaled into one. Because weight j coefficients scale by the j-th power under field dilation, v2 scales by a square. Odd-prime fields have two nonzero square classes; projective normalization alone is insufficient in finite fields for higher-weight elimination. Our corrected recurrence enumerates every raw v2 including zero.

## Corrected ten-case rerun

The corrected solver still eliminates a variable after the corresponding size cutoff but for A/B it sets the forced value using the inverse-series relation, i.e. h_j = -sum_{i=1}^a e_i h_(j-i), where e_i are signed elementary coefficients recovered from h_0..h_a. The right-hand side is adjusted by those forced values. C/D beyond degree are zero.

We test all raw branches up to the largest directional degree, recover monic root polynomials (reciprocal for A/B), require exactly the prescribed number of distinct roots in F_q, and test the cover directly for every point in the resulting A×B. Translation normalizes h1 to zero for these ten because a,b are units and det(M1_cd) is nonzero (verified per case), conditional on the stated translation-invariant sharp-grid model. Since x and y translation permits independent centering of A/B, and the first moment equations force C/D first coefficients to vanish, testing just the normalized system is justified for these cases.

Actual replay: all ten completed, no cap. Row4 gives six normalized covers, **exactly the dilation orbit of the already-known O1 witness**, not six new inequivalent constructions. Seven of the other pairs leave only a monomial state; the two Row48 pairs each yield six split candidates but direct A×B coverage rejects them all. Thus corrected test finds nine of ten excluded under the local sharp-grid assumptions and Row4 is a valid cover. Previous blanket ten-of-ten geometric exclusion must be withdrawn, not re-labelled as ten distinct counterexamples.

## Reproduced 511-pair census and independent filters

We reran all 48 pinned Wave65 candidate-row computations with ECM disabled, obtaining 511 distinct candidate row/q/m triples, 0 unfactored, and 218 historical LIVE statuses. This does not by itself prove that every applicable specialization is on this list, nor certify primality of every bad prime. Independent exact binomial calculation reproduces 339 nonzero det(M1_cd) and 14 a/b-divisibility boundary pairs.

The model here is a distinct-set rectangle A×B covered by x+y in C or x+my in D, with 0<m<q, m!=1, and c+d=a+b-2. The following necessary tests do not require coefficient-BFS normalization:

* Any size exceeding q is impossible: 77 pairs.
* A full diagonal (c=q or d=q) trivially covers the grid; 12 pairs are set aside **only if the theorem explicitly restricts to proper diagonal families**. These are not mathematically impossible configurations.
* If b=q and c,d<q, B=F_q, and D must contain (1-m)A + m(F_q minus C). Cauchy–Davenport gives d >= min(q,a+q-c-1)=a+q-c-1 (or d>=q), incompatible with d=a+q-c-2. If a=q the analogous sumset argument applies by symmetry. This excludes nine more pairs, conditional on proper diagonal families. All fourteen flagged boundary cases split into five impossible sizes and nine full-axis exclusions.
* If c=q-1 and s is the missing C value, the intersection A∩(s-B) has at least a+b-q elements. As m!=1, x+my=(1-m)x+ms is injective on that intersection. Therefore d>=a+b-q, contrary to d=a+b-q-1. An analogous argument works for d=q-1 (m!=0,1). This excludes six further pairs. In particular every previously capped q17 non-RK1 pair with c=16 is covered. Two q7 Q_ZERO cases fail distinct B size 11.

This accounts for 104 pairs (77+12+9+6) before the K0 test, leaving 407 unfiltered. The 12 trivial cases are scope exclusions, not no-cover proofs.

**K0 necessary condition.** Let P(X,Y)=prod_{c' in C}(X+Y-c') prod_{d' in D}(X+mY-d'), total degree a+b-2. Covering means P vanishes on A×B. The bivariate Lagrange functional

    sum_{x in A,y in B} P(x,y) / (A'(x) B'(y))

extracts exactly the coefficient of X^(a-1)Y^(b-1): powers below either respective threshold vanish in the univariate Lagrange sum, and the total degree is exactly the sum of thresholds. That coefficient is the binomial K0(a-1,b-1,c,d,m), independent of offsets. Therefore K0 mod q must be zero for a cover. This directly excludes 453/511 pairs independent of the status history, with 397 additional exclusions among the 407 not filtered geometrically. There are exactly ten remaining candidates in the supplied census (six marked LIVE, four historical W4/W6_ELIM), all with nonzero det(M1_cd) and a,b units:

| Row | Tuple | q | m | Historical |
|---|---|---:|---:|---|
| 1 | (4,11,10,3) | 73 | 33 | W4_ELIM |
| 3 | (4,11,8,5) | 2111 | 357 | W6_ELIM |
| 4 | (4,11,7,6) | 13 | 2 | LIVE_W6_SURV, known cover |
| 4 | (4,11,7,6) | 71 | 61 | W6_ELIM |
| 13 | (6,11,9,6) | 17 | 9 | LIVE_LOW_RK4 |
| 21 | (8,11,14,3) | 17 | 9 | LIVE_W4_FREE |
| 21 | (8,11,14,3) | 17 | 15 | W4_ELIM |
| 24 | (8,11,11,6) | 17 | 9 | LIVE_LOW_RK4 |
| 26 | (8,11,9,8) | 19 | 10 | LIVE_LOW_RK4 |
| 39 | (10,11,11,8) | 19 | 10 | LIVE_LOW_RK4 |

Among the 218 historically LIVE statuses, the geometry filters account for 80 (including 12 trivial-scope cases), and K0 excludes another 132 of the remaining 138. This is a classification of the given candidate census, not a completeness claim for arbitrary primes/slopes or for other H2/H3/char0 factors. In particular the 127 h1=0 W4 bypass tests concern nonzero v2 only, and the historical cap/no-monomial labels need not decide all admissible branches.

## Replay commands

    python3 -B -O verify_active_slot_counterexample.py
    python3 -B -O corrected_moment_recurrence.py
    python3 -B -O replay_ten_corrected.py
    python3 -B -O audit_h3_census.py <Wave65-pinned-H3-script> h3_census_geometry.tsv
    python3 -B -O replay_k0_small.py

Reproduce with the Wave65 derived pinned checker (not the Wave66 unvalidated optional cache). The source and logs in this directory preserve exact results. No default merge should proceed on claimed active-slot geometric exclusions. Re-derive the coupled moment method, revise symbolic/generic proof scopes and use necessary filters before extending computational searches.

The optional `replay_k0_small.py` run produced the known Row4 result and was then stopped during the next (lower-rank, larger state-space) case. It is explicitly **PARTIAL** (exit 130); no exclusion is claimed from that run for the other five historical LIVE or four historical W4/W6 cases. A safe next acceleration is weighted scaling with both square classes on nonzero v2, or exact reciprocal constraints plus early finite-field split-root checks. Larger-q branches need a separate exact symbolic argument or carefully bounded replay, not extrapolation from the known witness.
