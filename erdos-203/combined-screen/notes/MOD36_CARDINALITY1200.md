# At least 1,200 primes in a finite pure cover

There is **no finite pure covering system with at most 1,199 distinct
primes** $p>3$, with one target residue per prime. No restriction on
joint orders or their smoothness is imposed. This does not prove the
same bound for polynomial-coset hybrids, nor does it resolve Erdős #203.

~~~sh
python3 -S -O erdos-203/combined-screen/tools/verify_mod36_cardinality1200.py
~~~

The replay checks 5,713 prime/order pairs and all 35,000 gcd residuals.
It uses the full raw table, **not** the peeled core. The worst bound
over the 12 offset orbits is **0.991265963770**, at (0,0,0,0) with
block budgets (25,40,1134). The proof uses exact fractions and integer
upper rounding only; no floating-point optimization enters the test.

## Deletion schedule

Use the four mod-36 anchors and the probability vectors from the
[53-smooth certificate](SMOOTH_53_MOD36.md). For $q\ge5$ traverse
every available coordinate in decreasing order of $q$, drawing from
the complete order-35,000 table. Require $v_q(e_p)=1$, distinct
projective directions for this coordinate, and no reuse of a prime;
prefer smaller $e_p$, then smaller $p$. For $q\le100$ assign at most
$\max(1,\lfloor 24q/100\rfloor)$ lines, and for $q>100$ assign at
most ten, stopping sooner if not enough directions are available.
The resulting schedule assigns 3,006 primes to 1,068 coordinates.
The largest assigned coordinate is 34,883. Missing coordinates do not
need anchors: their measure stays uniform. When a selected prime is
not in the proposed cover, assign a dummy offset to that anchor.

With $k_q\ge2$ deleted lines the inflation over a uniform local cap is
$c_q=q/(q-k_q+1)$. When $k_q=1$ this is at most $q/(q-1)$, with
inflation 1 for transverse lines. All higher digits are uniform.
The mod-36 quotient contributes the exact factor $g/e_p$, where
$g=\gcd(e_p,36)$, times the associated local maximum mass and the odd
inflations. See the [order-35,000 note](ORDER35000_MOD36.md) for
cyclicity of the joint group, primitive forms, and the 12 orbit argument.

## A bound for every order above 35,000

Write $T=35000$. For each divisor $g$ of 36 and each orbit, compute
$M_g$, the largest mod-36 mass of a coset of any primitive linear
form modulo $g$. This scans all such forms up to multiplication by
units, whether or not they occur in the known table.

For an order $e>T$ let $S$ be the subset of inflated coordinates
$q\le100$ with $q\mid e$, and let $n$ count the inflated coordinates
$q>100$ with $q\mid e$. Put $d=g\prod_{q\in S}q$. Since the large
coordinates are at least 101, one prime's hit mass is at most

```math
gM_g\,\frac{(\prod_{q\in S}c_q)c_*^n}{\max(T+1,d\,101^n)},
\qquad c_*=\max_{q>100}c_q<101 .
```

There is **no bound on the number of factors of an actual tail order**.
Instead the displayed upper expression decreases with $n$ once
$n\ge3$ ($101^3>T+1$), so only $n=0,1,2,3$ need checking.
In the small-coordinate support enumeration, once $d\ge T+1$,
each additional small factor multiplies every candidate by
$c_q/q<1$; at that point descendants cannot increase the bound.
These are dominations of the ratio, not assumptions on $e$.
For the odd-only block, $g=1$; for the other two blocks the
replay conservatively maximizes over all $g$.

## Cardinality check

For each orbit, split the rows into orders supported on $`\{2,3\}`$,
orders coprime to 6, and mixed orders. A per-block list includes
the caps of known non-anchor rows and 1,199 copies of the appropriate
tail cap. It suffices to take the largest $i,j,k$ entries for a
budget split $i+j+k=1199$. This allows more tail choices than could
actually occur, and therefore bounds every cover with at most 1,199
primes. Each individual cap is rounded **up** to a multiple of
$10^{-12}$ using integer division.

The first two block unions are independent under the chosen measure.
If $A,B,C$ are the respective prefix sums, replace $A,B$ by
$\min(A,1),\min(B,1)$ before evaluating $A+B+C-AB$.
This expression is nondecreasing on the clipped domain. Enumerate
every budget split, for every orbit, and check the strict inequality.
This argument uses neither peeling nor a claim about an LP optimum.

## Suggested independent audit

Check that the support bound above dominates orders containing five
or more small odd factors, that the list of primitive mod-$g$ forms
uses the CRT over the 2- and 3-parts, and that tail entries can occupy
any budget slot without introducing an undercount. Recompute all
12 orbit bounds and keep this pure-cover result separate from any
hybrid or universal claim. No result has been submitted to a review site.

### Regression for the first crossing

The traversal evaluates each newly formed support **before** pruning
its descendants. In the exact regression with small coordinates
5, 7, 11, and 97, the product jumps from 385 to 37,345. The complete
support gives 1/18,000, strictly larger than the best bound for
any proper subset. The replay rejects any change that skips that
crossing node. This is a test of the upper-bound calculation, not
a claim about existence of a prime of that order.
