# Independent C++17 W30-S4 arithmetic and group audit

Scope: fixed-width arithmetic and exact rounded pair envelope implementation; not a proof of the inherited mathematical envelope or of any global claim. Inputs are canonical from the pinned Python producer, not arbitrary attacker-controlled payloads.

## Width analysis, actual q=47..97, cutoff e<=100,000,000

* Each row has q-adic depth at most 4. Used q_pows entries have index <=8 and denominator q^(v1+v2) <= e1*e2 <= 10^16. The remaining precomputed powers may wrap modulo 2^128 (unsigned, defined), but are never read in this domain.
* dodd product and q powers together <=e1*e2; multiplying in C++ cannot exceed 10^16 before removing common factors. Shared determinant ratio denominator product <=min(e1,e2)<=10^8. Direction entries are <=r^v<=e_i. Mask bits remain below 128 since earlier r<q<=97.
* Host validates 1+2*max_ng11<24; actual n_mb_d is nonnegative and <=23, since the pooled 5/7 term is counted once and each common r>=11 removes one from the sum. With S=10^24, 2*S*20^23 has 181 bits and 17^23*10^16 has 148 bits. Quotients/ceil fit u128; simple worst mb_hi <=ceil(2*S*(20/17)^23)<2^90.
* Actual rho numerators <=17712 and denominators <=9467 (read all 15 buckets); their weighted denominators <=9467*10^16, far below 128 bits. Thus generic numerator/quotient arithmetic fits.
* Affine alpha is a fraction of finite kernel-grid counts with numerator and denominator <=20736. Hence an_num_n<=20736^2*5184, aff_base_den<=20736^2*2257; tail_den<=e_i factors combined<=10^16. All affine products below 2^150. Positive denominator guaranteed by canonical producer including origin in all kernels. Quotient values fit u128. Long division remainder shifts stay below 2^256 under these bounds.
* Even allowing the coarse cardinality two distinct rows for each e<=100M, the sum of unordered terms and count*2 fit u256 and u64 respectively. No observed width failure on this range. A new cutoff must revalidate bounds.

## Group and rounding

Host groups disjoint rows by normalized gradients, serializes each exactly once, and lists all group pairs g1<=g2 once. For g1!=g2, Cartesian product is the unordered cross-group set; for same group, j>i, excluding diagonal. Each unordered pair is evaluated once with factor two already incorporated in its rounded envelope; cross count adds two only on shallow transverse q directions. For nmb=0 kernel deliberately rounds S/den before multiplying by 2, matching prior producer; otherwise rounds 2*S*D^nmb/den. It then performs generic and affine interval selection, followed by upper rounding using gcd(det,m)/m.

## Release boundary

Standalone kernel does not enforce the canonical producer contract: malformed or omitted/duplicate groups, zero denominators, overflowing decimal fields, inconsistent masks, etc. can silently change output or crash. It must not be offered as a proof checker for arbitrary input. Pin the whole transitive source and normalized inputs; alternatively emit and check a host manifest requiring exact group partition and complete triangular group-pair bijection, decimal bounds, nonzero denominator, valid masks and valuations. This is independent of proof-level validation of the inherited law.

The test script constructs canonical-shaped random models, exact Python Fraction pair oracle, and omission mutations. These are differential arithmetic tests and not primality or geometric truth checks.
