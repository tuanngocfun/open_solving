# Wave 105 Track 4 independent audit

## Verdict

**RELEASE (conditional algebra and m=2 local result only); HOLD (unqualified actual-cover transfer).** The full-row r=1 theorem is valid, but the supplied higher-weight routine checks only four coefficient patterns, and the local F11 cover routine hardcodes slope m=2. These cannot establish a universal actual-cover bridge.

## Conditional r=1 theorem, exact proof

For prime p>=5, N>=4 and nonzero a1, rescale the system by a1. The full-row equations for s=0,...,N-2 are

`b*C(N,s)+S*C(N-2,s)+C(N,s+2)=0` in F_p.

Rows 0 and 1 have determinant -2 and uniquely imply b=C(N,3), S=-C(N+1,3). The determinant of the first three rows with columns C(N,s), C(N-2,s), C(N,s+2) equals -6*C(N+1,4). Therefore consistency forces N mod p in {-1,0,1,2}; denominators 3!, 4! are units.

Summing the complete equations as coefficients gives
```
(1+t)^N (1+b t^2) + S t^2 (1+t)^(N-2)
    = 1 + N t + b N t^(N+1) + b t^(N+2).
```
The coefficients at degrees 0,1,N+1,N+2 agree by construction; all intervening coefficients are exactly the equations.

- For N=0 or 1 mod p, b=S=0, contradicting the coefficient of t^N.
- For N=2 mod p, b=0, S=-1, and the left side is (1+t)^(N-2)(1+2t), degree N-1>=3, unlike the right side.
- For N=-1 mod p, b=-1, S=0, cancellation of (1-t) yields (1+t)^(N+1)=1+t^(N+1). By the base-p digit expansion and Frobenius, this occurs iff N+1 is a power of p: the smallest nonzero base-p digit gives a nonzero intermediate coefficient unless it is the sole digit, equal to 1.

Conversely this polynomial identity implies every row. If a1=0, rows 0 and 1 imply b=S=0, and this pair satisfies every row for any N,p; the prime-power restriction is absent.

## Fixed-row higher-weight model: genuine A of cardinality 3

Stock `audit_survivor_branches_r2_r3_r4` checks only [1,1,0,0,0], [1,1,1,1,1], [1,10,1,10,1], and [1,0,1,0,1], not all actual subset reciprocal series. The independent script `actual_moments.py` exhausts all C(11,3)=165 distinct sets A, computes complete homogeneous moments via combinations-with-replacement (not supplier recurrence), and solves each weight by testing all 121 candidates (b_r,S_r). Result: all 165 fail; 155 first fail at r=2 and 10 first fail at r=3. All 15 A1=0 cases fail at r=2.

Analytic proof within the **specified fixed-row system**: for N=10,p=11, C(10,s)=(-1)^s; C(8,s)=(-1)^s(s+1)(s+2)/2 for s=0..8. At r=1, b1=-a1, S1=0. In r=2, rows 0,1 imply b2=a1^2-a2 and S2=0; near the end, s=7,8, where the shift by 4 exceeds 10, force a2=0. Inductively r=3,4 give b_r=(-a1)^r, S_r=0 and force a_r=0 (compare early rows to rows near the boundary where the shift 2r is out of range). This forces h2=h3=h4=0. For A with three distinct elements, the inverse series satisfies h2=e1*h1-e2, h3=e1*h2-e2*h1+e3 and h4=e1*h3-e2*h2+e3*h1. Hence e1=h1, e2=h1^2, e3=h1^3, and h4=h1^4=0 forces h1=0, e1=e2=e3=0. The monic cubic having the three A-elements as roots would equal x^3, impossible for distinct elements.

This establishes the fixed-row model without the supplier's sample limitation. It does not establish that these nine equations at every weight follow from an actual arbitrary local cover. Such a transfer remains separate.

## Slope scope of local cover theorem

Stock `exhaustive_f11_cover_search` is complete for m=2 under common dilation and separate translations: every 3-element A can be normalized to {0,1,a3}, and all 55 missing pairs for B and all C with cardinality<=10 are represented. D_min is uniquely determined by A,B,C. But it hardcodes (x+2*y)%11; slope m is **not** removed by these affine transformations. Thus the phrase "no cover with c+d<=10 in F11" requires m=2 or separate proof of the relevant slope.

Independent alternative: bipartite graph on z=x+y and w=x+m*y for x in A,y in B; a cover is exactly a vertex cover. A matching of size 11 proves c+d>=11. Tested all 9075 unnormalized A,B pairs for all 9 slopes m=2..10. m=2,3,4,5,6,9,10 all have perfect matchings. m=7,8 each have 605 pairs with maximum matching 10 and 8470 with matching 11. Explicit exact counterexamples to the unqualified result:

- m=7, A={0,1,2}, B=F11 minus {0,3}, C={8}, D={2,3,4,5,6,7,8,9,10}. Each of 27 pairs is covered, c+d=10.
- m=8, A={0,1,2}, B=F11 minus {0,1}, C={0,3,4,5,6,7,8,9,10}, D={5}. Again 27/27 covered, c+d=10.

Neither witness has (c,d)=(5,5). The broad statement is false independent of whether m=7,8 is a physically relevant slope in the H3 survivor. Need bind the actual slope to source ledger or qualify clearly.

## Gate defects and recommendations

`build_report()` PASS predicate checks exact agreement for r=1, determinant, A1=0 and only `hits_3_9_5_5==0`. It ignores `hits_c_plus_d_le_10`, `min_c_plus_d_observed`, and all higher-weight branch results. Therefore a PASS exit code is not evidence of all claimed assertions. Require complete counts and all separately claimed conclusions in the gate. Also `realizes_survivor_branch: False` is hard-coded independently of computed hits. Derive it from computed outcomes and exact scope.

The stock Cauchy-Davenport observation gives a construction achieving 11, not a lower bound for mixed C,D. The independent matching provides a lower bound for m=2.

No general #203 claim; Issue #4 must remain open pending correct transfer, source coverage and other unresolved cases.

## Independent replay receipts

- `python3 -BO independent.py`: independently generated Pascal rows mod p and eliminated two pivot rows; 25,347/25,347 theorem and 25,347/25,347 degenerate checks; 59 surviving (N,p) pairs matching supplier ledger exactly. 
- `python3 -BO actual_moments.py`: 165/165 genuine 3-element reciprocal sequences fail the specified model by r3.
- `python3 -BO all_slopes.py`: 81,675 graphs (9 slopes ×9075 unnormalized pairs); for all 1210 nonperfect graphs enumerated all 2048 C masks using union-DP. Exactly 605 covers with c+d<=10 for each m=7 and m=8 (and zero for every other slope); **zero balanced 5+5 covers at all nine slopes**. For perfect graphs, matching proves no cover of size<=10. This independently strengthens the narrowly specified survivor exclusion even without a slope pin.
- Separate stock Track 4 invocation under `-BO` was stopped before it produced output, to avoid duplicate competing CPU work with the root master replay. No stock exit-0 is claimed from this specialist. Independently reproduced all central mathematical counts and extended slope coverage as above.
