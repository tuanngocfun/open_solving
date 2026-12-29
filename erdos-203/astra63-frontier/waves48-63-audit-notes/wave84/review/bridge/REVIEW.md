# Wave 84 T02 independent arithmetic bridge audit

## Live source and independent counts

Live source execution at pinned checkout 9bc26314f58b79f950fc30ef8277b8be8708ad64, Python optimized mode: **9/9 PASS**, 3,215 ms. The submitted source's constrained GCD strips every prime factor of an improper common order (by maximal proper divisors and complete valuation stripping). For each direction the slope criterion exactly characterizes the projection exponent vector, and the AP product bound is conservative: distinct primes p with order e divide p−1, so they have p≡1 mod lcm(e,2). Therefore the product of the first n integers greater than one in that progression is no larger than the product of any n distinct eligible prime divisors. Charging every unknown k>K at 1/(K+1) is conservative.

The independent implementation takes a materially different arithmetic route: first form full GCD(2^(qk)−1,3^(qk)−1), strip full improper-order support for all maximal proper divisors, then impose each slope constraint and bound counts by successive floor division. It enumerates 4,000 common-order GCDs and all 16,000 direction caps, independently enumerating each exclusive cell and matching the complete reported fractions and directional bounds at both cutoffs. See independent_bridge.py/json.

| q | K=500 total | K=1000 total |
|---:|---:|---:|
| 17 | 15997 | 31926 |
| 19 | 18001 | 35941 |
| 23 | 22028 | 43990 |
| 29 | 28029 | 55985 |

The source checks all 16 minimum support orders against inherited values, but does not separately re-test the 16 earlier prime witnesses; existence of a prime divisor of primitive support follows arithmetically. Independent previous W83 prime witness proof is preserved. For each q≥17 the template's line counts and exclusive cells are exact. For fixed projected supports and no other lines, each exclusive cell can only be covered by primes projected to its own mandatory line. Union bound in that cell gives Σ(1/k)≥1. Each distinct selected prime is assigned to exactly one projected line, so summing over L_m mandatory lines gives Σ(1/k)≥L_m. Exact direction caps c_k and tail 1/(K+1) then give N_m≥ceil((L_m−δ_m)(K+1)), δ_m=Σ_{k≤K}c_k(1/k−1/(K+1)). The additional minimum-order bound is L_m k_min. This proves the reported inequalities for the restricted model only: every selected prime has q|e_p, precisely one coset per distinct p, fixed four-family projection and no other direction support.

The nondiv law is also correct, and independently verified for all 20 small sample primes by checking CRT permutations and the resulting subgroup histogram. The source's factor-of-q attenuation compares rates at the *same hypothetical e*; an actual e cannot simultaneously be divisible and coprime to q. It is not an ordering between different primes.

## New exact arbitrary-modulus fiber law (includes both T02 and T03)

Let Q≥2 be any integer, H=<2,3> mod p cyclic of order e=e_p, g=gcd(Q,e), and let the common exponent period be divisible by both Q and e. Fix (x0,y0) mod Q. Writing x=x0+Qu, y=y0+Qv, the image of exponent products on the fiber is 2^x0 3^y0 H^Q, where H^Q=<2^Q,3^Q> has cardinality e/g. This image is equidistributed: the exponent pairs in the fiber form a finite abelian group translated by (x0,y0), mapped surjectively to H^Q by the homomorphism (u,v)→2^(Qu)3^(Qv). Consequently the conditional mass of a given nonempty target p-coset equals **g/e** on its projected support, and zero elsewhere. Projection support is an affine coset of the kernel of (Z/QZ)²→H/H^Q, of index g. For squarefree Q=q1q2, a prime with neither q dividing e gives the full product support; exactly one gives a line×whole support; both give line×line with separately determined slopes (CRT decomposition of the cyclic quotient). This is rigorous for arbitrary finite period, taking a multiple if necessary.

## New mixed-model inequality with q∤e primes

Let S0 be the selected nondividing-order primes, and L0=lcm(e_p:p∈S0), with L0=1 for the empty set. Since gcd(L0,q)=1, the *entire union* of their chosen prime cosets has a constant conditional mass U on every q-fiber; not merely an upper bound by the sum of individual masses. Proof: their union depends only on (x,y) modulo L0, and CRT makes those residues uniform conditional on any q-fiber. One may use any certified upper bound U0≥U, truncated at one.

On every mandatory-line exclusive cell, the q-dividing primes assigned to that line must cover the uncovered 1−U fraction. If no other projected line can cover that cell, the necessary union inequality is Σ(1/k)≥1−U. Hence sum by direction m and use the same caps to get the mixed lower bound

    N_m >= max(0, ceil((L_m(1-U0)-delta_m)*(K+1)),
                     ceil(L_m(1-U0)*k_min(q,m))).

This bound counts only q-dividing primes, and is conditional on U0 and the same fixed projected supports; nondividing prime count must be added separately. We record examples for U0=1/4,1/2,3/4,99/100, not assert those coverage budgets in general.

A stronger conditional result is available if every q-dividing prime assigned to these lines has gcd(k,L0)=1 and U<1. Since gcd(q,L0)=1, then gcd(e_p,L0)=1, and conditional on the q-fiber the nondividing union is independent from each such prime's chosen coset. Its conditional mass *among the remaining uncovered subfiber* is exactly 1/k, because the coprime CRT coordinates remain product independent. Cancellation of the positive uncovered mass proves the full original Σ(1/k)≥1 and hence the K1000 bounds unchanged despite adding arbitrary jointly coprime nondividing primes. If only some primes are coprime, the necessary line inequality becomes Σ_{coprime}(1/k)+Σ_{noncoprime}min(1,1/(k(1−U)))≥1 from the conditional union bound. This highlights what mixed-order interactions must be controlled. General selected nondividing primes need not be jointly coprime with the divisors, and U may be one; no unconditional general cover conclusion is asserted.

## Reproduction

```sh
python3 -B -O SOURCE/w84_t02_arithmetic_bridge_k_and_nondiv.py --repo CHECKOUT --out t02_live.json
python3 -B -O independent_bridge.py --live t02_live.json --out independent_bridge.json
```

CHECKOUT = 9bc26314f58b79f950fc30ef8277b8be8708ad64. No private data or external operations. Issue #4 stays OPEN; HOLD PR #2. Actual-prime labels/offset selection, additional projected supports, shared order factors and global arithmetic compatibility remain unresolved.
