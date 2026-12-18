# Fixed-law thinning of the verified mod-36 cardinality certificate

This is independent of the index-at-most-two cube frontier. With the old
fixed-law arithmetic certificates, the finite pure and noncube hybrid models
require at least **1,210** distinct fixed primes; the finite cube hybrid
model requires at least **1,265**. No bound on order or index is added.

**Lemma.** Fix one probability law for \(N\) sets. If every \(M\)-subset
of these sets has union measure at most \(U\), with \(M\le N\), then
the whole union has measure at most \(NU/M\). For a uniform \(M\)-subset,
a point of the whole union belongs to at least one specified set and that
set is selected with probability \(M/N\). Integrate and use the upper
bound on all subset unions.

**Why the law is fixed here.** Choose the mod-36 base law using the offsets
of the four selected anchors of the actual system, and the odd coordinate
reference laws using the pinned deletion schedule with actual offsets or
legal dummies. Keep the whole CRT torus and algebraic holes fixed, so
all admissible factorization cosets have zero mass. When looking at a
subset, an anchor omitted from it can retain the same prescribed offset
as a dummy. The replay's fixed law bounds **every choice** of at most
1,199 fixed rows by the corresponding cap: it maximizes over offsets
and splits, or uses a conservative tail cap. This is stronger than merely
knowing that each small subset is not a cover, which would not be enough
to use the lemma. Row weights and the deletion schedule are not recomputed.

**Arithmetic.** The pinned replay (with conservative upward decimal rounding) bounds \(U\) by
\(0.991265963771\) in the pure case,
\(0.991267629941\) in the noncube hybrid case, and
\(0.948316868428\) in the cube hybrid case. For the first two,
\(1209U<1199\), and for the last, \(1264U<1199\).
For systems with fewer than 1,199 rows use the original certificate.
The argument is an exact consequence of those replay bounds, not an
independent refactor of the original prime pools, and does not solve #203.

Sources: [public vcmt52 review](https://erdosproblemaday.com/submission/vcmt52),
[pinned proof and replay instructions](https://github.com/tuanngocfun/open_solving/blob/3696c5e1078f78bc57ed55fb153dae42257d4e50/erdos-203/combined-screen/notes/MOD36_HYBRID1200.md).

## Earlier tail calculation (historical)

`check_primitive_tail_census.py` independently enumerates **730** genuine
joint-order prime rows with orders in (35,000, 40,000], including **582**
through 39000. For each order $e$, begin with
$\gcd(2^e-1,3^e-1)$. Repeatedly remove the gcd with
$\gcd(2^{e/q}-1,3^{e/q}-1)$ for each prime $q\mid e$. Every proper
divisor of $e$ divides one of these $e/q$, so precisely the primes of
exact joint order $e$ survive (any residual powers are harmless).
Every remaining prime is $1\bmod e$, and is odd, so for $e$ odd one
can test only $1\bmod 2e$. Standard trial division in this progression
finds all factors: any composite candidate would have a smaller
remaining eligible prime factor and would already have been removed.
The output digest pins the rows in ascending $p$ order.

This census has since been priced by the [unrestricted cardinality replay](mod36/README.md). The value 40,000 is a cutoff in the calculation, not a restriction on the covers or a claim of 3,000 primes.
