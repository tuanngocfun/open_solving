# Independent council: index-free directional capacity

**PASS, exact local necessary condition, not global closure.**

I independently regenerated the two polynomial-only witnesses using all proper divisors instead of prime-divisor stripping, canonical normal relations using modular powers instead of short vectors, and binomial-coefficient convolution instead of repeated linear factors. Results:
- q=11,M=1,B=88: raw 92, primitive 18, directional N=18,D=8, histogram [2,3,0,0,0,1,3,0,2,3,2,2], coefficient [X^8 Y^10]=8 mod11 (also [X^9 Y^9]=6). Here N=q−1+D=18, so Jamison strict inequality does not apply.
- q=13,M=1,B=116: raw 138, primitive 24, directional N=24,D=12, histogram [3,1,4,2,3,1,2,1,0,3,1,2,1,0], coefficient [X^12 Y^12]=4 mod13. Again N=q−1+D=24.
Neither count nor max-direction criterion fires in either case.

Proof: for p|G(e), p>3, the least joint exponent e_p divides e. If e_p<e, some prime r|e has e_p|e/r; repeated gcd division removes all p-power factors, while p with e_p=e cannot divide any G(e/r). Remaining P_e has exact primitive *prime support*, not necessarily radical. Since e divides p−1, each such p≥e+1. Hence n distinct such primes dividing D imply D≥(e+1)^n, giving exact integer capacity floor_log(D,e+1). This does not need factoring D.

For each p|P_e and q|e, a=2^(e/q), b=3^(e/q) generate the unique order-q subgroup; cannot both equal 1. If a!=1, b=a^t uniquely, so the fresh line has normal (1,t); else normal (0,1). gcd(P_e,b−a^t) and gcd(P_e,a−1) partition prime support, though they need not preserve the full valuation of P_e. Their integer log capacity remains valid. The original short primitive relation orthogonal modulo q tests precisely the same support (multiplicities may differ); independent canonical relations give identical capacities on the two claimed examples. No floating-point logarithms.

Scope: q must divide the lcm of actual selected row orders, with maximal q-depth M. On each maximal-depth fibre, fixing everything except the last q-adic digit of each coordinate, each maximal row is empty or an affine line in F_q² with the stated normal (the lift step is L/q=(e/q)*unit modulo q). Lower-depth rows are constant in fibre. A capacity histogram enlarges every possible active set; if its leading homogeneous product has a central coefficient, it cannot cover the grid at any choice of shifts. Indeed reduce by X^q−X,Y^q−Y: a highest-degree central coefficient survives and lower terms cannot cancel it. Thus every covered fibre must already be covered by lower-depth rows, contradicting inclusion minimality if a maximal-depth row is selected. Consequently hypotheses imply at least one maximal q-row has cofactor s=e/q^M>B. With q absent or larger M or s>B the test makes no claim; no bounded p or index is assumed, but B and M are essential. No conclusion for all covers or original Erdős #203.

Run python3 -B -O verify.py (stdlib, no bare asserts).
