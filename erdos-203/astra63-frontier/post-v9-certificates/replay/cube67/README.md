# Stage 67: a cube-hybrid necessary condition

**Partial result.** Assume a finite covering in the polynomial-coset hybrid
model of the Erdős #203 manuscript, with cube multiplier and subgroup index
$i_p=(p-1)/e_p\le 2$ for every prime used for a fixed-prime cell. Such a
cover must include **at least two distinct even-order index-two primes**
whose joint orders have a prime divisor **at least 71**. This complements,
but is not to be added to, the nested Cube61 rank counts. There is no bound
on the actual joint orders; $D=128{,}000{,}000$ splits the proof sums. Nothing
here settles #203 or excludes the full family of cube hybrids.

## Accounting

Use the same reference product law, predecessor distortions, anchor/residual
split, and old-family suffix ledger as in the parent Cube61 certificate.
The reserve at the end of stage 61 is
`12494181618440947363363 / 2834352000000000000000000` after
the previously certified positive finite pair replacements. Stage 67 is
the next prime-coordinate step. Change no stage coefficient for $q\le61$
and do not reoptimize the schedule.

For $q=67$, charge the new (even-order index-two) diagonal and the pairs
of new cells with either another new or an old cell. The old-only terms
are already paid. The ordinary BBMST second-moment coefficient is
$1/[4\delta_q(1-\delta_q)]$ with $\delta_{67}=19/100$. The earlier
conditional deletion at $7$ remains exactly as in the parent: it can
inflate only rows using coordinate $7$. All odd algebraic punctures
are still handled by the same saturated single-row majorants and the
vanishing of transverse intersections at the origin, not by an
assumption that exact deep intersections always decrease.

| Term | Exact upper charge, or credit as marked |
|---|---:|
| Positive genuine finite pairs, $D=128{,}000{,}000$ | `2857263125552/10^16` |
| Analytic exterior including all orders $e>D$ | `3329690778596147/10^18` |
| Eight-anchor credit on genuine finite subcensus, $D=4{,}000{,}000$ | `91358893889/10^16` |
| Residual after the refined stage 67 | `2272711281663152184019/2834352000000000000000000` (see exact replay) |

The C++ and analytic counters each identify 5,087 old and 2,194 new
genuine orders (counting the two possible primes at an overlapping
order separately), hence $2\cdot5087\cdot2194+2194^2$ ordered
positive terms. The $D=4{,}000{,}000$ C++ replay independently matches
the reference column in the eight-anchor charge. The full
$D=128{,}000{,}000$ C++ ledger contains those same terms, with the same
per-pair upward rounding. Replace only their upper terms by the
eight-anchor upper terms, leaving the analytic exterior, including
its signed live/live subtraction, untouched. No earlier credit is
reused.

### Exterior formula

Let $O$ and $E$ be the infinite raw order shapes for the old and
new rows. Write $e=2^a3^bq^cw$ with $c\ge1$ and with $w$
supported on odd primes below $q$ other than 3. For $O$ allow
$a\in\{1,2\}$, $a\ge3,b=0$, or $a=b=0$ (the latter for
odd-order index two), and for $E$ allow $a\ge2,b\ge1$.
Exact prime/order checks identify the finite live set $L_j$ and
the finite absent set $B_j$ in each family $j$ for $e\le D$.
The residue restrictions for an odd order, in particular
$e\equiv11\pmod{12}$, are automatic for genuine odd index-two
rows (both 2 and 3 are squares). Dropping restrictions on unseen
raw shapes is conservative.

The raw positive bilinear kernel $K$ uses predecessor
max-depth denominators and the factors $\lambda_r$ at each used
odd coordinate, including the worst-case reference multiplier
where an earlier line was deleted. At the stage itself the
denominator is $q^{c+c'}$. The global cube/base factor $45/64$
safely bounds the $3/4$ puncture factor and the $15/16$ 2-adic
anchor factor against the max-depth, rather than the transverse,
denominator. For example, a transverse 2-adic pair saves at
least $1/2$ relative to max-depth, which is stronger than
$15/16$. The exact exterior for either ordered pair of family
types $(U,V)$ in this raw kernel is:

```text
K(U,V) − K(B_U,V) − K(U,B_V) + K(B_U,B_V) − K(L_U,L_V).
```

The first term is the geometric Euler product. At 2 and 3 the
combined raw constants are $9/4$ (old–new) and $3/2$
(new–new); they follow by summing $r^{-\max(a,b)}$ over the
stated exponent ranges. At each $5\le r<q$ the local factor is
$1+\lambda_r(3r-1)/(r-1)^2$, and $q$ contributes
$(q-1)^{-2}$. For two finite sets, expanding the local factor
after factoring out each row's separate $r^{-v_r}$ and
$\lambda_r$ weights gives buckets for common prime-power
divisors. The coefficients for depth 1 and depth $j\ge2$
are $r/\lambda_r-1$ and
$(r^j-r^{j-1})/\lambda_r$; all are nonnegative. Use
$\lambda_r=1$ at 2 and 3. Round every positive term outward up
and every term to be subtracted outward down. The verifier
applies twice the old–new exterior plus the new–new exterior.

### Turning the reserve into a rank

On any outsider row $e=12n, p=24n+1$, the cube hole gives the
$3/4$ factor. The anchor $p=5$ cuts $1/4$ of its conditional
2-primary mass when their mod-2 directions differ. Otherwise
$p=17$ cuts $1/16$: its mod-2 direction is $[0:1]$, not
$[1:1]$, so the appropriate 2-adic determinant is odd. Even a
dummy anchor is already paid in the original union. The rank check
uses only these two anchors and unconditional odd-coordinate caps;
it does not rely on eight-anchor outsider geometry.

Sieve every $p=24n+1$ for $n\le65{,}536$, and verify its exact
joint order with modular powers. The largest surviving rank cap
with $P^+(e)>67$ is $25/31536$ at $p=1753$. For
$n>65{,}536$ the per-prime upper is at most $1/(16n^{3/4})$:
for all active earlier coordinates the replay verifies
$\operatorname{cap}(r)^4\le r$, and the default
$\operatorname{cap}(r)=10/7$ satisfies $(10/7)^4<5$.
The exact integer comparison
$(16\cdot25/31536)^4\cdot65537^3>1$ excludes any unseen
competitor. The final reserve exceeds $25/31536$, so one
such prime cannot suffice. Without the $q=67$ subcensus credit,
the reserve misses this rank by approximately $3.56\cdot10^{-8}$;
the improvement is not inferred from rounded decimals.

## Method limit

At the frozen reserve and with the same finite pair scorer, the
already-enumerated genuine contributions $D\le4{,}000{,}000$ at
$71\le q\le103$ alone force `0.0008167454107228` in that
nonnegative **upper-bound formula**, before any analytic exterior.
Even granting zero cost to every remaining *finite* pair at
$q=67$ outside the current replacement, the corresponding
$q\le107$ floor `0.0008651827723791` is still larger than
the resulting reserve. This is a limit of the fixed certificate
recipe, not a lower bound on actual covering probability or a
verdict for the full index-two problem. No new stage beyond 67
was charged.

## Replay

From this directory (normally a child of the sealed frontier certificate):

```sh
bash replay.sh /path/to/frontier-certificate
```

The parent argument can be omitted when the old logs and
`check_deep_ledger.py` are in the immediately enclosing directory.
The command requires Python 3, C++17, Node.js, and GNU diff. It
compares all five regenerated logs byte-for-byte.
