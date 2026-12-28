# Independent analytic tail and bounded-order obstruction

**Scope:** finite covering systems with distinct primes, one intercept coset per prime. The Erdős problem, which permits other depths, slopes, and no a priori cardinality cap, remains open. The package's claimed tail divergence is valid for the *unrestricted prime pool* (not for every fixed positive multiplier, selected finite covering or additional restriction).

## Positive-density subsets, hence divergence (no GRH needed)

Fix an odd prime q in {5,7,11,13,17,19} and any slope s modulo q². At primes p different from 2,3,q with v_q(p−1)=2, let g be a primitive root and write the discrete logarithms of 2,3 as A,B. The conditions A unit modulo q and B=sA modulo q² force q²|e_p and the specified projected normalized slope.

For t≥1 put K=Q(ζ_{q^t}). The classes of 2,3,ζ_{q^t} are independent modulo q-th powers in K: valuations above 2 and 3 are unramified, and ζ_{q^t} has no q-th root in K. Kummer theory consequently gives independent logarithms mod q^t in the two radical extensions and independence of the next cyclotomic degree q extension. At split rational primes these residue symbols are uniform; conjugation scales the two logs by a common unit, so the stated valuation and slope conditions are conjugacy-invariant. Chebotarev yields the natural density of v_q(p−1)=t as q^{-t}, with uniformly distributed A,B mod q^t. In particular t=2 yields a positive-density slope subset of density (q−1)/q^5.

More generally, joint order has q-adic valuation t−min(v_q(A),v_q(B),t). Summation gives densities
- P(q²|e_p) = Σ_{t≥2} q^{-t}(1−q^{-2(t−1)}) = (q+1)/(q³−1);
- P(q∥e_p) = (q²−1)/(q³−1);
- conditioned on q²|e_p a fixed slope with first normal a unit has probability 1/[q(q+1)], by counting primitive pairs mod q². Total fixed-slope density 1/[q(q³−1)].

The infinite level passage is justified by omitted p≡1 mod q^T of fixed progression density 1/φ(q^T)→0. For positive-density Chebotarev subset P_s, partial summation gives Σ_{p≤Y,p∈P_s}1/p ∼ δ_s log log Y, and q²/e_p≥q²/(p−1)>q²/p. Consequently the unrestricted reciprocal charges diverge at least as Ω(log log Y) for each fixed start cutoff. The existence of such sparse but positive-density tails means an absolute summable tail bound independent of cardinality/compatibility is unavailable for this prime pool. This argument does **not** establish the same for q=3, where the unramified valuation premise at 3 fails; nor does it prove W71's separate odd-order density formula.

## New finite certificate eliminates the prime cutoff for bounded cardinality

For e multiple of Q=q² and e<X, every prime with joint order e divides gcd(2^e−1,3^e−1). For X=(311,879,2923,9933,12026,14772), respectively, we explicitly factored all **192** such gcds. The certificate is in tail/low_order_certificate.json, generator optional; the standalone stdlib checker verifies exact factor products, distinct factors, deterministic trial primality (all factors ≤50M), exact joint order by prime-divisor reductions and normalized slope. No census claim is required. For any prime not enumerated with q²|e_p, its joint order is at least Qt where t=ceil(X/Q).

In a depth-two class, any prime contributes weight w=Q/e_p=1/(e_p/Q). For K distinct chosen primes, a sharp bound relative to this enumeration takes largest K known weights and fills remaining slots by 1/t. For K=2q, the exact unconditional upper bound for all G1,G2 primes (allowing repeated tilt classes) is:

|q|2q-prime weight bound|any depth-two bound|necessary G1+G2 cardinality under fiber dual|necessary any-depth-two cardinality|
|--:|--:|--:|--:|--:|
|5|10/13|257/195|52|45|
|7|7/9|61/60|108|104|
|11|22/25|1373/825|250|231|
|13|54443/58233|24781129559/17721815958|679|652|
|17|551/616|17551/13860|669|653|
|19|38/41|9412211/9675180|738|737|

All G1+G2 bounds are <1: no selection of ≤2q distinct G1/G2 primes can cover even a compatible full fiber, including primes arbitrarily large and arbitrary intercepts. In particular this strengthens W72's finite-census one-per-tilt obstruction without importing its minima or all-hits sums.

For the last two columns use the uniform origin-fiber dual on points (qu,qv), u,v nonzero modulo q. Any depth-two projected primitive line intersects there in at most q−1 points: either its intercept is nonzero mod q and misses entirely, or restriction to origin fiber becomes a nontrivial affine line in F_q². The same count holds for q−1 bound when one coefficient is zero. Conditional lift mass ≤w for each compatible origin point. Hence a cover of all these lifts solely by depth-two primes requires total weight ≥q−1. If the enumerated low-order pool is n primes with total charge C<q−1 and every omitted weight ≤1/t, a necessary cardinality is n+ceil((q−1−C)t). For K<n, C alone bounds the sum. For K≥n, the formula follows because all enumerated charges exceed 1/t and so the top K bound is C+(K−n)/t.

These numerical lower bounds apply **only** to covers using depth-two or greater primes in the chosen q-adic projection, or to the residual escape set after all other depths have provably failed to hit it. Depth-one and coprime-order cosets can contribute to these same lifts; the argument does not exclude a mixed-depth cover. Next research priority: account for these extra classes on each fiber, then use finite order enumeration or a structural budget/cardinality bound to control otherwise divergent tails.

Command: `python3 -B -O tail/verify_low_order.py`; log preserved. No 50M scanner, floating-point arithmetic, or asserted factorization assumptions are used.
