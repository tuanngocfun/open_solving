# T03 independent review: exact directional obstruction

**Verdict: PASS with corrected cohort accounting.** The known-only bounds are rigorous, not full finite exclusions until residuals are discharged. The source's 473/518 scan is reproduced using a new integer-scaled implementation.

## Proof

For each prime $p$, write $e_p=|\langle2,3\rangle\bmod p|$. When $q\mid e_p$, its affine coset projects to a line of normal $(a,b)\bmod q$; all occupied $q$-cells have conditional hit mass $q/e_p$. When $q\nmid e_p$, its mass is uniformly $1/e_p$. This follows from the homomorphism onto the cyclic group of joint order: the image of $Q\mathbb{Z}^2$ has order $e_p/\gcd(e_p,Q)$ and each nonempty fiber has equal mass.

Write $M=\sum_{p\in K}1/e_p$. Choose a parallel direction with total weight $W$ and its $k<q$ heaviest terms summing to $S_k$. Their assigned projected lines strike at most $k$ distinct strips. On the remaining at least $q-k$ strips, their contribution is zero. Transversal directions meet each strip in one cell, so their average contribution remains exactly their unconditional mass (as does any unprojected term). Other parallel lines contribute at most $q/(q-k)$ times their unconditional mass. Thus some cell has union mass bounded by
$$
B_K=M-W+\frac{q}{q-k}(W-S_k).
$$
For residual bin $(d,c_d)$ with at most $c_d$ distinct primes of order $d$, the residual contribution to the average is at most $c_d/d$ when $q\nmid d$, and $qc_d/((q-k)d)$ otherwise. This is a conditional average bound over the remaining strips; it is **not** a pointwise bound on every cell. If total is strictly less than one, a full cover is impossible. No factorization of composite residual bins is needed provided exact multiplicative reconstruction and AP cap on distinct primes are proved.

For a mixed background $U<1$, conditional mass of a line among underlying uncovered points is bounded by $\min(1,1/(k(1-U)))$ when $e_p=qk$. Equality to $1/k$ follows if the background joint period $L_0$ is coprime to $qk$, using independence in the conditional fiber. Without coprimality the equality can fail. Independent exhaustive finite enumeration reproduces $7/15\ne1/2$ for $q=3,p=7,B=\{5,17\}$ with $U=19/64$, exact bound $32/45$. Other two cases give $1/2,1/6$. 1,300 deterministic random finite-cell scenarios independently verify the average bound and arbitrary residual direction charge.

## Census and overlaps

Independent replay of the pinned C++ census produces SHA-256 `fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d`, 49,240 incidences/557 IDs. A new scan (integer-scaled by $L$, exact Fraction final) gives:
- 473/518 directional hits, including all 98 old Cartesian screens.
- 12/12 T01 promotions occur in the 98 Cartesian screens and in both T02/T03.
- All 133 T02 enhanced screens occur in T03; union **473**, not 606.
- After T01, with 51/557 certified, the outstanding screen counts are **461 directional, 121 T02, union 461**, and 45 remain outside both.

The source synthesis's assertion that all 133 T02 screens were disjoint from 51 final certs is false: both T02/T03 use baseline39, so subtract the 12 newly completed IDs. Scope remains known-only.

## New independently promoted period

$L=10575180$: full exact GMP GCD of (2^L-1,3^L-1) obtained via direct powers and modular route (byte-identical), 945 bits. All 77 known primes trial-verified, order and valuation checked, full product reconstructs GCD; residual $R=1$. Best direction q=3, k=2, normal (1,2), selected primes 7 and 37:
$$
B_K=\frac{1777357}{2115036}<1,\qquad 1-B_K=\frac{337679}{2115036}.
$$
This ID is not in T01 12, T02 133 or prior 39. Hence cumulative **52/557** exact finite-period exclusions, **505** remaining, **460** directional screens (all 121 T02 still inside), and 45 outside both. This does not resolve #3 historical provenance or #4 unrestricted lifting.

## Replay

Using pinned base checkout (not requiring access to any private queue) and `BASE=erdos-203/astra63-frontier/waves48-63-audit-notes`:
1. Compile `$BASE/wave84/review/ge100/ge100_census.cpp` with g++ -O3. Enumerate cutoff 22000000 over sorted 557 IDs from public s17/s18/s19_ge100.txt files in wave67 selected W64 replay inputs. Save TSV.
2. Compile `$BASE/wave85/review/promoted/direct_gcd.cpp` and `$BASE/wave85/review/council/promotion_modular_gcd.cpp` with g++ -O3 -lgmpxx -lgmp. Execute each with argument 10575180, compare byte-identical TSV files before using GCD output.
3. With live W86 T02 JSON from standalone gate run, execute `python3 -B -O t03_peer.py --repo <repo> --census <census.tsv> --gcd <direct.tsv> --t02 <w86_t02_live.json> --out t03_peer.json`.
4. Execute `python3 -B -O t03_mixed_and_tail_peer.py` and compare JSON.
