# Independent T03 review: fiber laws and integer offsets

**PASS (scoped).** The Q=2 pilot is independently certified by an analytic contradiction, rather than relying on source DFS. The period was already excluded by the W84 overlap bound, so this is a separate proof technique, not an additional exclusion.

## General fiber law

For a prime $p>3$, let $H=\langle 2,3\rangle$ be cyclic of order $e$. Choose generator $h$; $2=h^a$ and $3=h^b$, with $\gcd(a,b,e)=1$. For a common multiple $L$ of $e$ and $Q$, within the fiber $(x,y)=(x_0,y_0)$ modulo $Q$, write $x=x_0+Qu$, $y=y_0+Qv$. The homomorphism $(u,v)\mapsto Q(au+bv)\bmod e$ is onto $\gcd(Q,e)\mathbb Z/e\mathbb Z$, and each target in its image has the same number of preimages. Thus the conditional target mass is $g/e$ with $g=\gcd(Q,e)$, on exactly $Q^2/g$ projected cells, and 0 on the others.

For a prime q dividing e, put k=e/q. If a set of background primes has common period L0 coprime to q, the background union has uniform mass U on every modulo-q fiber by CRT. When gcd(k,L0)=1, (u,v) modulo k and modulo L0 are independent; conditional mass on the uncovered complement is exactly 1/k on the projected support, provided U<1. Without the coprimality condition the general elementary upper bound is min(1,(1/k)/(1−U)), not necessarily 1/k. The direct counterexample q=3, background primes {5,17}, p=7 gives U=19/64 and conditional 7/15 rather than 1/2.

The independent script enumerates all 15 source cases directly on tori (including the larger moduli) plus 48 additional composite/prime-power modulus cases: 63 cases, 6267 projected cells. It also checks 9 mixed-background offset combinations. No source logarithm or DFS routines are imported.

## Integer-direction obstruction theorem (new simplification)

Fix a finite exponent period and its full distinct prime support. Each prime may contribute at most one target coset. Let $M=\sum_p 1/e_p$. For prime q dividing the period L, primes with q not dividing e have uniform projected conditional mass, while those with q dividing e each choose one affine line modulo q and contribute q/e on that line only.

Fix one direction group D (all projected lines parallel), weight $W=\sum_{p\in D}1/e_p$. For any integer k with 1≤k<q, select k distinct primes in D with total weight S_k (maximised by choosing largest weights). Their selected offsets occupy at most k parallel lines, so there exist q−k parallel lines avoiding all k chosen supports. On their union:
* each background or transverse-direction prime has average conditional mass exactly 1/e_p (a transverse line meets every parallel line once);
* remaining primes of D have average mass at most q/e_p divided by (q−k), even if all their projected lines lie inside the union.

Therefore some cell has conditional sum at most

$$
M-W+\frac{q}{q-k}(W-S_k).
$$

If this is strictly below 1, no one-target-per-distinct-prime assignment can cover the fixed period. This is a necessary finite conditional mass constraint, not a bound on the overall covered fraction. It does not require enumerating exponentially many integer offsets. For $q=2$, $k=1$, it reduces to $M-(2/e_{p_0}-W)$.

For L=10057320, the independently recomputed GMP GCD has 874 bits and the 73 factor primes multiply with exact valuations to the GCD. All orders are verified by modular exponent and minimality tests, all primes by trial division. M=47893/47892. Direction (1,1) has W=4070681/10057320 and contains p=5 with e=4. The average conditional mass on its opposite diagonal pair is at most 9099551/10057320<1. The direction (0,1) independently gives 247637/257880<1 from p=7. Either single contradiction excludes every offset choice. W84 already had strict pair-overlap bound 1393033849/1470883050; this is not a 36th period exclusion.

## Source implementation audit

* The source's DFS exhausts binary choices with safely optimistic remaining mass bounds; fixing the first offset is justified by translation symmetry. Its node cap cannot produce false INFEASIBLE since cap exhaustion returns NODE_CAP_REACHED.
* With cells labelled (0,0),(0,1),(1,0),(1,1), source names (1,0) and (0,1) support pairs in reverse. This is one consistent global x↔y permutation and does not affect infeasibility or exact search count, but the reported cell labels of a feasible assignment would require correction.
* The noncoprime checker contains an unnecessary floor-division expression on Fractions in one conditional branch; this is not generally the upper bound 1/(k(1−U)). The current counterexample uses the other branch and remains valid. Replace with direct exact Fraction division before expanding mixed background cases.
* The source relies on the pinned W84 factor record for completeness rather than re-verifying it; the independent GMP replay and exact factor-product verification above discharge this for L=10057320.
* No result here changes #3/#4 original closure obligations or supplies a global Erdős #203 proof.

## Replay (from review/integer)

```sh
gcc -O2 "$REPO/erdos-203/astra63-frontier/waves48-63-audit-notes/wave84/review/ge100/ge100_full.c" -lgmp -o /tmp/w85_integer_gcd
/tmp/w85_integer_gcd 10057320 > /tmp/w85_integer_full_gcd.txt
python3 -B -O verify_integer_peer.py --repo "$REPO" --full-gcd /tmp/w85_integer_full_gcd.txt --out /tmp/w85_integer_peer.json
python3 -B -O scan_direction_bounds.py --repo "$REPO" --extra-json ../ge100/independent.json --extra-gcd ../ge100/direct_gcd.tsv --out /tmp/w85_direction_scan.json
```

## Expanded complete-period scan

After direct-factor review of T01, the proof above was applied to **35/35** fully factored periods (all 25 W84 records, including complete deterministically certified residual bins and two promotions, plus ten W85 rows with exact GCDs and factor records). The extra input uses the independent GE100 replay results. Each factor product and minimal order was independently rechecked; all 35 periods pass the analytic obstruction already at q=2 and the prime-q search supplies an equal or stronger conditional certificate. All 35 best conditional-fiber bounds are numerically below the recorded pair-overlap global bounds, but these are different metrics; the inequality does **not** make the conditional-fiber bound a global covered-fraction estimate. All 35 periods already had valid pair-overlap exclusions. This scan therefore yields zero additional distinct exclusions.
