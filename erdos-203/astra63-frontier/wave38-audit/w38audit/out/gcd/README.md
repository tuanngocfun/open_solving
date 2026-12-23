# Wave 38 independent GCD-direction producer and sparse-period theorem

## Scope
All claims are about finite pure periodic covers of exponent pairs, where a prime row `p>3` has joint order $e=\operatorname{lcm}(\operatorname{ord}_p(2),\operatorname{ord}_p(3))$. A fixed candidate period L is a multiple of every e. No restriction on p or i_p is used. This does not exclude hybrids or arbitrary compositeness and does not solve Erdős #203.

## Exact independent regeneration
- `L=72072`: 36 actual order types; maximum 36036 (>35000); seven valid maximal-depth deletions, none left.
- `L=330330`: 30 actual order types; maximum 330330; six valid deletions, none left.
- `L=510510`: 34 actual order types; maximum 102102; five valid deletions, none left.
These are second proofs of the three named claims, not proofs of all 7/15 unnamed claimed universes. The W34/35 structured verifier has a mathematical bug: it removes every row with q dividing e on merely checking their count $<2q-1$. $q$ parallel lines can cover $\operatorname{AG}(2,q)$; furthermore removal must operate on the maximal q-primary depth, where the lower-depth rows are constant. This independent exact proof does not use that invalid step.

Thresholds independently reproduced (scan includes first failure except the last two):
| q | M | largest scanned B with no-cover witness |
|---:|---:|---:|
|11|1|91|
|13|1|119|
|37|1|419|
|41|1|438|
|43|1|491|
|47|1|571|
|5|2|41|
|7|2|59|
|11|2|111|
|13|2|131|
|17|2|183|
|19|2|>=260|
|23|2|>=260|

Each is a local necessary condition: an inclusion-minimal finite pure cover with maximal q-depth M needs some row $e=q^Ms$ with $q$ not dividing $s$ and $s>B$. No upper bound on p or index is assumed. Failure to find a proof at the next B is not a cover construction.

### Proof method
Let $G_e=\gcd(2^e-1,3^e-1)$. Strip all prime power factors shared with each proper-divisor $G_d$, $d\mid e$. The remaining $P_e$ has prime support exactly the primes of joint order e. For $q\mid e$ set $a=2^{e/q}$, $b=3^{e/q}$ modulo $P_e$. The $q+1$ gcd buckets $\gcd(P_e,a^m-b)$ for $m=0,\ldots,q-1$, and $\gcd(P_e,a-1)$, partition the prime support. Every prime in a bucket is at least e+1; floor log base e+1 of the bucket bounds the number of distinct prime rows (even if the gcd does not retain the full valuation of a prime). For finite order universe, sum capacities by direction. On a coset of $(L/q)\mathbb{Z}^2$ modulo $L$, maximal q-depth rows are empty or one affine line, and lower-depth rows are constant. To show the maximal rows can be deleted, rule out coverage by even the enlarged direction multiset. Four independent necessary conditions used: $N\ge q$; if max multiplicity $M_{\mathrm{dir}}<q$ then $N-M_{\mathrm{dir}}\ge q$; if $D\le q$ the dual affine blocking theorem gives $N\ge q-1+D$; if $N\le2q-2$, a nonzero leading homogeneous coefficient $X^iY^{N-i}$ with both powers $<q$ obstructs coverage. The latter follows because the polynomial product of all affine forms would vanish on $\mathbb{F}_q^2$, whereas the central homogeneous monomial survives reduction mod $X^q-X$ and $Y^q-Y$. Delete the entire maximal layer if one condition fails. Repeat until fixed point.

All operations use integer GCD and modular powers, not a heuristic prime factorization. C++ GMP helper merely accelerates G_e; pure-stdlib fallback is enabled when missing. Spot GCD parity is checked every 127 rows, and every returned G_e divides both powers. Expected thresholds and trace results are in replay.jsonl.

## New parameter-uniform infinite sparse-period exclusion
**Theorem.** Suppose no finite pure cover has all orders dividing an integer L0. For each odd prime q not dividing L0 with $q^2\ge3\cdot2^{L_0-1}$, no finite pure cover has all orders dividing q L0.

**Proof.** Each q-active candidate prime $p>3$ has $q\mid e_p\mid qL_0$ and $e_p\mid(p-1)$; since q is odd and p odd, $p=1+2qh$ for positive $h$. All such p divide $2^{qL_0}-1$. If q distinct candidates existed, their sorted h values are at least 1,..,q, so the product of those primes exceeds $(2q)^q q!$. The classical integral lower bound $\log(q!)\ge\int_1^q\log x\,dx=q\log q-q+1$ implies $q!>(q/3)^q$ (because e<3). Consequently the product exceeds $(2q^2/3)^q\ge2^{qL_0}$, contradiction. Hence the total number of q-active candidates is $<q$. On the maximal q-fibre the nonactive rows are constant, and fewer than q active affine lines cannot fill $\mathbb{F}_q^2$. Thus every pure cover would remain a cover after all q-active rows are deleted. Its remaining e divide L0, contradiction.

This extends inductively: starting from an excluded L0, append any sequence of distinct odd primes q_j with $q_j^2\ge3\cdot2^{L_{j-1}-1}$, $L_j=q_jL_{j-1}$. Every period in this parameterized family is excluded. E.g. L0=6 is excluded because the only possible row is p=7 (joint order6, density1/6), so every L=6q with prime q>=11 is excluded. L0=12 is excluded by an exact density test ($G_{12}=5\cdot7\cdot13$, $e=4,6,12$, total $1/2$), so every L=12q for prime q>=79 is excluded. The sparse growth threshold is extremely restrictive; this is not all squarefree/smooth periods, and not enough to close unrestricted finite-cover or original questions. No novelty claim.

## Reproduce
Run from artifact directory:
```sh
g++ -O3 -std=c++17 gcd_batch.cpp -lgmpxx -lgmp -o gcd_batch
python3 -B -O producer.py --L 72072 330330 510510 --layer 11 1 100 --layer 13 1 130 --layer 37 1 430 --layer 41 1 450 --layer 43 1 510 --layer 47 1 590 --layer 5 2 50 --layer 7 2 65 --layer 11 2 120 --layer 13 2 145 --layer 17 2 200 --layer 19 2 260 --layer 23 2 260 > replay_fresh.jsonl
cmp replay_fresh.jsonl replay.jsonl
```
