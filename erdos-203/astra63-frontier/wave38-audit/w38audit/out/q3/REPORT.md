# Independent Wave 34–35 q=3 contraction and homogeneous polynomial audit

## Exact q=3 replay: PASS

From the Wave33 polynomial core p≤500,000, index≤3, regenerate genuine prime orders and the maximal-depth contraction with arbitrary independent line offsets. At q=3, maximal order depth 8, exactly five rows:

|p|joint order e|reduced divisor d=e/3|normal mod 3|
|---:|---:|---:|---|
|131221|131220|43740|(1,1)|
|183709|183708|61236|(1,2)|
|209953|104976|34992|(1,2)|
|328051|328050|109350|(1,1)|
|459271|459270|153090|(0,1)|

Independent prime trial division, order minimization, primitive root search and discrete logarithms verify each row. With four offset states per row (three affine offsets and absent), exact $4^5=1024$ possibilities: 36 full covers, zero covers with a missing row. On every uncovered lower-depth fibre all five rows are therefore required; replace the maximal-depth family by the intersection of the five projected lower congruences. Every original full cover still covers under this relaxation. Projected intersections may enlarge actual feasible base points, which is safe. Subsequent q=2 depth13 contraction of p40961 and p188417 gives final 6743 genuine+2 synthetic=6745 sets. This is neither a prime-count lower bound nor a global budget debit.

The original supplied q3 verifier merely checks arithmetic of a hardcoded diagonal; it does not reconstruct any prime or lattice. Our independent matrix $[a\ b\ \operatorname{diag}(d)]$ has product of moduli 1568989254304630811520000 and gcd of all 5×5 minors 836828256240. The index of the kernel lattice in Z² is therefore 1874923848000. Diagonal vectors (1530900,0),(0,1224720) directly satisfy each congruence; their determinant equals that exact index, hence they are a basis (HNF). The SNF invariants are (306180,6123600). Every nonempty coset has exact density 1/1874923848000; empty intersections have density 0. Improvement over 1/lcm(d) is 306180, v2(index)=6.

## Polynomial completeness: finite empirical only

Let H be the product of normalized homogeneous line forms. A surviving coefficient with each exponent <q certifies noncoverage for every offset, since ideal reduction modulo $X^q-X,\ Y^q-Y$ does not alter that top-degree coefficient. Converse is not supplied by this argument. Independent exact offset search over all histograms N≤9 verifies q=2 (220 cases), q=3 (715), q=5 (5005), zero discrepancies. Search is exact: duplicates can be enlarged to distinct offsets if count≤q, max≥q permits a parallel cover; full directions permit pencil; for at least two directions translate one active line from each to zero, then branch on an uncovered point by selecting a remaining line through it. A successful partial assignment can be padded to the histogram. Every failure exhausts the allowed choices. No claim of universal completeness.

Extension q=7 with N≤2q−2=12: all 125970 histograms; 110125 excluded algebraically, every one of 15845 remaining cases admits an exact cover, using 646823 search nodes. This is new bounded computational evidence, not a finite-field theorem for arbitrary q.

## Replay from audit release root

```sh
python3 -B -O w38audit/out/q3/reconstruct.py > w38audit/out/q3/reconstructed.json
python3 -B -O w38audit/out/q3/verify_projection.py
python3 -B -O w38audit/out/q3/verify_h_bounded.py
python3 -B -O w38audit/out/q3/h_q7_extended.py
```

The reconstruction uses previously supplied w32audit/out/peeling and peel_scale artifacts; exact coefficient/offset and lattice verifiers are local and use only stdlib. No bare asserts. No deduction into inherited BBMST ledger.
