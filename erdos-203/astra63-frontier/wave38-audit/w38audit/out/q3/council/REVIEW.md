# Independent council verdict: PASS (finite synthetic relaxation)

Rechecked all 6,750 genuine rows of the **archived preceding, already-certified polynomial core** using trial division primality and joint order reduction. The maximal 3-adic depth is 8, with precisely the five primes listed in the producer's report. The offsets at this depth can independently be any of the three line values, or empty. A direct modular-power set enumeration (no discrete logarithm normals imported) gives exactly 36 full covers out of 4^5=1,024 and zero full covers with any missing row.

Why contraction preserves a hypothesized cover: on each lower-coordinate fibre of the lifted period, all rows of lower q-depth are constant; if none covers it, the five high rows must all be active. Thus that lower base point lies in the intersection of their respective projected congruences modulo e/3. Replacing all five original cosets by this synthetic intersection times the entire top fibre enlarges their possible contribution on the uncovered base, preserving the implication of coverage. This is not a proof that every synthetic point really is covered by the original five rows.

Index of the homogeneous projected lattice independently calculated by prime power CRT: for each prime power n in lcm(d), normalize actual modular-power pair onto its cyclic subgroup using the generator with full prime power order, then enumerate x and count compatible y residues via nested congruences. Local kernel counts (n,kernel,index) are (16,4,64), (2187,1,4782969), (25,5,125), (7,1,49). Their exact product index is 1,874,923,848,000. Both diagonal HNF vectors checked directly by modular powers; determinant equals the index. Nonempty cosets have exact reciprocal-index density; incompatible offsets give empty set. Gain versus lcm-only denominator =306180. The projected object is one synthetic intersection, not one genuine prime, and no global BBMST charge is changed.

For q7,N≤12, the independent checker enumerates histograms using stars and bars, computes the top coefficient via grouped binomial polynomials, and validates every actual positive offset assignment returned by the supplied exact search by evaluating the affine forms at all 49 grid points. Parallel/pencil easy cases have explicit witnesses. A nonzero homogeneous coefficient with both exponents <q remains after quotient reduction because all altered monomials lose degree, proving each negative. The method tests a bounded finite collection; no universal converse of the homogeneous obstruction follows.

Replay from package root:
```sh
python3 -B -O w38audit/out/q3/council/verify.py
python3 -B -O w38audit/out/q3/council/verify_h7.py
```
