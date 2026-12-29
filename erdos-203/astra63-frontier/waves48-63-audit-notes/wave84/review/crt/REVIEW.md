# W84 T03 — independent two-moduli and local lifting audit

## Submitted scope and replay

The submitted track was run at checkout 9bc26314f58b79f950fc30ef8277b8be8708ad64 under `python3 -B -O`: **PASS 11/11**, 3882 ms. Source `t03_live.json` retained.

An independent SymPy prime census computes ord(2), ord(3) separately and their LCM; projective slopes are discrete logs relative to a primitive q-th root instead of the source's repeated powers of 2. The finite p<=200,000 source census matches **all 233 eligible prime/pair records** and exact Fraction density sums in all four pairs:

| Pair | Eligible primes | Distinct slope pairs | Template | Diagonal/offdiag | Template Σ1/e | Template ΣQ/e |
|---|---:|---:|---:|---:|---|---|
|13,17|88|73|3|0/3|21517/256508512|21517/1160672|
|17,19|57|53|2|1/1|83/1290708|83/3996|
|17,23|44|42|3|0/3|51225/752138548|51225/1923628|
|19,23|44|41|1|0/1|1/133722|1/306|

All eight exact density entries per pair and every template witness match the submitted source, not merely counts. Independent offset check for **every** eligible prime, not only the smallest: if H=<2,3> is the cyclic subgroup of order e, choose generator h using primitive_root(p). For Q=q1q2 dividing e, the map h^j -> (projected offsets mod q1,q2), j=0..Q−1, is bijective. Independent direct enumeration confirms all Q offset pairs for 233 records. This proves simultaneous offset surjectivity for a single prime's allowed fixed directions; it does not mean the same prime can be used multiple times or that any assignment of many lines to distinct primes is possible. The direction census is finite, not an all-primes obstruction.

For the local statement, the exact earlier independent W83 cover peer was freshly rerun. The q17 correction, 833 omitted-output-label obstruction, unique four-label hitting set, unimodular rank-29 kernel, 90 sharpness instances and necessary 22 multiplicity corollary all refer to the stated local model only, not general covering.

Minor source issues: its argparse default path is an obsolete /tmp/repo_w82; always pass --repo. The initial empty iteration in verify_crt_offsets_realized is harmless dead code. Source checks that four census groups were scanned but does not independently bind output census cardinalities or exact masses; the alternative implementation does so for this actual run. No false result found.

## Replay

```sh
python3 -B -O SOURCE/w84_t03_two_moduli_crt_compatibility.py --repo CHECKOUT --out t03_live.json
python3 -B -O census_peer.py --live t03_live.json --out census_peer.json
python3 -B -O CHECKOUT/erdos-203/astra63-frontier/waves48-63-audit-notes/wave83/review/council/cover_peer.py --out local_peer.json
```

No private queue accessed. Keep PR #2 HOLD and issue #4 OPEN.

## New all-prime finite-order capacity certificate (restricted simultaneous support)

This goes beyond the submitted finite-prime census: scan exact orders e=Qk, Q=q1 q2, 1≤k≤500 for each of the four modulus pairs using a separate C++17/GMP direct gcd and slope-filter implementation. All 2,000 cases completed, 18 nontrivial direction-pair bins.

For e=Qk, the integer G=gcd(2^e−1,3^e−1) has precisely the prime divisors with joint order dividing e. For each prime divisor d of e, let H=gcd(G,2^(e/d)−1,3^(e/d)−1); repeatedly divide out gcd(G,H) until coprime. Every proper order divides e/d for some prime divisor d of e, so final G contains exactly the full valuations of exact-order primes. For a projection at q|e, put h=e/q, then a prime dividing G has slope 0 iff it divides 3^h−1, slope ∞ iff 2^h−1, slope +1 iff 3^h−2^h, slope −1 iff 6^h−1. Since its joint order equals e, its coefficient vector mod q is nonzero. Intersect gcd filters for both q1,q2 to get exact support integer R for each direction pair. R=1 certifies no such prime at this k regardless of prime size; R>1 certifies at least one prime exists. For unhit direction pairs minimum cofactor is ≥501 (not infinite). Hit direction pair minima within K=500:

| Pair | Direction pairs and first k |
|---|---|
|13,17| (0,∞):166; (+1,∞):92 |
|17,19| (∞,∞):54; (+1,∞):358; (+1,+1):468; (−1,+1):444 |
|17,23| (0,∞):406; (∞,0):46; (+1,+1):350; (−1,∞):412; (−1,−1):332 |
|19,23| (0,∞):174; (+1,0):306; (+1,+1):361; (−1,+1):270 |

Each exact-order p satisfies p≡1 mod lcm(e,2), since p is odd and e divides p−1. The product of first n possible positive integers in the progression gives a lower bound on product of n distinct prime divisors of R. Thus AP cap c_k = maximum n with such product ≤R is a valid upper bound on distinct primes at a given direction pair and k, regardless of factoring status. All caps here are 1 (verified by integer packing).

For q1,q2≥17 consider both fixed four-family supports from template A,B,C,D (vertical indices complement A, horizontal complement B, sum indices C, difference indices D). **Every prescribed line has at least one exclusive point**, independently verified by direct F_q² enumeration. Thus every prescribed line pair has a chosen pair of exclusive points. For the considered cover model, restrict every actual prime to Q|e_p and prescribed directions AND projected lines at both fields (no other projected supports); each distinct prime gives one arithmetic coset. Let L be number of such line pairs for one direction pair. Since CRT grants a product point pair for every chosen exclusive pair, its fiber can receive contribution only from primes projecting onto that line pair. Every such coset has relative conditional mass Q/e_p=1/k, exactly by quotient restriction in the cyclic subgroup of order e_p and common period multiple of e_p,Q. Sum the at-least-one mass inequalities over these L disjoint line pairs. Each prime contributes to only one prescribed line pair. With N distinct primes of that direction pair and all k>500 contributing at most 1/501, we obtain
[
  L \le {N\over 501}+\sum_{k=1}^{500}c_k\left({1\over k}-{1\over501}\right).
]
All coefficients of c_k positive. Hence integer N lower bound is ceiling of the corresponding exact rational expression, additionally maxed with L times the exact minimum/lower bound on k. Summing across the 16 direction pairs does not reuse primes because each has fixed directions. Result:

| Pair | Prescribed line pairs | Exclusive cell pairs | Restricted distinct prime count lower bound |
|---|---:|---:|---:|
|17,19|1,152|18,000|577,143|
|17,23|1,408|26,160|705,399|
|19,23|1,584|32,700|793,583|

No geometry claim is made for q=13. No upper prime cutoff was used for these lower bounds; the order cutoff tail is conservatively retained. **Still not a global Erdős obstruction:** allowing q∤e_p in either field, additional directions/projected supports, or multiple cosets per prime invalidates the exclusive-line-pair charging model. No claim these bounds are attainable. They expose why fixed two-field template lifts are costly, rather than ruling out arbitrary actual-prime covers.

Replay:
```sh
g++ -O3 -std=c++17 -Wall -Wextra primitive_two_moduli.cpp -lgmpxx -lgmp -o /tmp/w84_two_mod
(for p in '13 17' '17 19' '17 23' '19 23'; do /tmp/w84_two_mod $p 500; done) > /tmp/w84_two_mod.tsv
cmp /tmp/w84_two_mod.tsv two_moduli_k500.tsv
python3 -B -O two_moduli_bounds.py --tsv /tmp/w84_two_mod.tsv --K 500 --out /tmp/w84_two_mod.json
cmp /tmp/w84_two_mod.json two_moduli_bounds.json
```
First actual C++ run completed all pairs; exact Fraction report generated successfully.
