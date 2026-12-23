# Full joint orders with at most three extra prime coordinates cannot cover

**Theorem.** No finite pure covering system for Erdős #203 can use only
primes $p>3$ whose joint order is $e_p=p-1$ with at most three distinct
prime divisors at least 5. The valuations, order, offsets and size of the
finite prime pool are unrestricted. This does not exclude general pure
covers or hybrid covers and does not solve Erdős #203.

Replay from the repository root:

~~~sh
g++ -std=c++17 -O3 -Wall -Wextra -Werror \
  erdos-203/combined-screen/tools/verify_primitive_three_odd_coordinates.cpp \
  -o /tmp/erdos203_three
/tmp/erdos203_three
python3 -S -O erdos-203/combined-screen/tools/check_primitive_three_census.py
~~~

Every bound uses integer arithmetic (including 128-bit intermediates).
The replay prints upper bounds in units of $10^{-15}$; nonpositive
denominators and inconsistent intervals are rejected.

## Distortion and transverse intersections

Use the same uniform 2,3-primary base and [BBMST half-threshold
distortion](https://arxiv.org/html/2211.01417#S3) as in
[the two-coordinate proof](PRIMITIVE_TWO_ODD_COORDINATES.md).
Assign each non-base row to its greatest prime divisor $q\ge5$.
After processing that fibre, the mass of its stage union is at most
the previous distribution's second moment in its uniform fibre
density. The later kernels preserve this mass. Each earlier odd
primary coordinate costs at most a factor 2 for its joint
constraint; unconstrained coordinates cost nothing. These facts
do not assume the distorted coordinates are independent.

Both the old pair bound and the tightened bound multiply by $1/(uu')$
from the current fibre, where $u=q^c,u'=q^{c'}$. Write $g=2^a3^b$
for a row's base order. Start the base projection of an ordered pair
with $1/\operatorname{lcm}(g,g')$. At any prime $r$ shared by the
pair (other than the current fibre $q$), if the directions modulo $r$
differ, the uniform intersection of the projected cosets is exactly
$r^{-(v_1+v_2)}$, not just at most $r^{-\max(v_1,v_2)}$.
Indeed, primitive local characters at moduli $r^{v_1},r^{v_2}$ have
coefficient vectors that are reductions of vectors modulo
$r^{\max(v_1,v_2)}$. Nonparallelism makes the two-by-two matrix
invertible over that ring. Its projection to the two target moduli
is surjective, so every pair of prescribed offsets has the same
number of preimages. Parallel directions retain the old maximum
valuation bound. Distortion multiplies the resulting intersection
bound only once at each constrained odd $r$; the uniform base
needs no such factor.

For a full-order row compute its direction from
$A=2^{(p-1)/r}$ and $B=3^{(p-1)/r}$ modulo $p$. If $A\ne1$ use the
unique $j\bmod r$ with $A^j=B$ (direction $(1,j)$);
if $A=1$ the direction is $(0,1)$. Full order rules out $A=B=1$.
This is enough to compare the mod-$r$ reductions of the local
characters; no higher discrete logarithms or offsets are needed.
The replay uses directions at 2 and 3 and at shared earlier odd
primes at most 53, **only for pairs of actual enumerated rows**.

For base-only rows the replay also uses a tree of guaranteed
overlaps. When two base rows are transverse at *every* shared
prime, their full base intersection has mass $1/(gg')$,
independently of offsets. Pick a maximum-weight forest of available
edges and insert the rows parent-first in each rooted tree. Each
non-root row contributes at most its own mass minus the
intersection with its parent; no overlap is subtracted twice from
one newly added row. Dummy cosets with arbitrary offsets can be
added for missing rows. Above the arithmetic cutoff, use the same
geometric base bound as in the earlier proof, with no deductions
for overlaps.

## Pair sums for all orders

Let $D_q$ be the offset-uniform **old** pair bound, with shared slopes
always treated as unknown. As before, one candidate $e+1$ exists per
order, $24\nmid e$, and the base exponent regions $U,V$ have total
pair factor 6. A stage row can have zero, one or two earlier primes.
The odd contribution to the all-tuples pair sum is the sum of
coefficients of $x^i y^j$ with $0\le i,j\le2$ in

$$
\prod_{5\le r<q,\ r\ {\mathrm{prime}}}(1+w_r x+w_r y+z_rxy),
\quad
w_r=\frac{2}{r-1},\quad z_r=\frac{2(r+1)}{(r-1)^2}.
$$

A factor counts no use of $r$, use only in the first or second row,
or use in both rows. For the last case the exponent sum is
$2\sum_{d,d'\ge1}r^{-\max(d,d')}=z_r$.
Multiply by $6/(q-1)^2$ to obtain $L_q$.

For a fixed row, let $E$ be its earlier-odd support and
$w,z$ the first and second elementary symmetric sums of $w_r$ over
earlier primes **not** in $E$. For each $r^d$ in the row define
$c_r=d+1/(r-1)$. The odd row sum factor is

$$
\left(\prod_{r\in E}2/r^d\right)
\left[1+w+z+(1+w)\sum_{r\in E}c_r+\sum_{r<s\in E}c_rc_s\right].
$$

A column that also uses $r$ contributes $c_r$ instead of 1 after
factoring $2/r^d$; it uses one of the two available column coordinates.
Multiplying by the base row sum $F_g$ of the two-coordinate proof
and $1/[u(q-1)]$ gives the full row sum $L_q(i)$.

## Exact complement at small stages

For $q\le32767$, let $P$ be the full tuple prefix of orders
$e\le T=4{,}000{,}000$, including composite $e+1$, and let $A\subseteq P$
be its genuine full-order rows. For sets of rows write $D(S,S')$ for
the sum of $D_q$ over $S\times S'$. The remaining tuples $R$
are the complement of $P$ in the full infinite parametrization.
Writing $L(S)=\sum_{i\in S}L_q(i)$ gives the exact identities

$$
D(A,R)=L(A)-D(A,P),\qquad
D(R,R)=L_q-2L(P)+D(P,P).
$$

The moment is bounded by the tightened $A\times A$ sum plus
$2D(A,R)+D(R,R)$. No slope estimate for unenumerated rows is assumed.
The program rounds each positive contribution upward and each
subtracted contribution downward, including terms inside the
polynomial and the row sums. Lower bounds for nonnegative
quantities may be clamped at zero. Unlike doubling the sum of
all rows outside $P$ against all columns, the exact complement
does not charge pairs of missing rows twice or cross them against
rows already proved impossible in the prefix.

The head census contains 1,173,256 candidate tuples and 134,969
genuine rows. A prime-first pass, separately computing the two orders
by successive prime division, reproduced the genuine counts by number
of extra coordinates: 8,339, 74,049, 52,581, respectively, and 14
base-only rows. It also found 8,928 four-coordinate and 273
five-coordinate rows in the same window, which are outside this theorem.

## All remaining stages

For $32767<q\le B=2^{21}-1$, add $L_q$ directly by the capped
polynomial recurrence. Let $P_*(x,y)$ denote the polynomial after
processing all primes through $B$, retaining bidegrees at most
$(2,2)$. For a larger odd $q$ in a block with
$2^{K+j}\le(q-1)/2<2^{K+j+1}$, $K=20$, each additional block of
earlier primes adds at most 1 to the sum of $w_r$, since
$w_r=1/((r-1)/2)$ and the block admits at most as many integers
as its lower endpoint. Also $z_r\le2w_r$. Thus the added factors
are coefficientwise bounded by
$\exp((j+1)(x+y+2xy))$. Compare nonnegative coefficients using
$1+X\preceq\exp X$ for each local polynomial's nonconstant part.
Only terms through the fourth power of $x+y+2xy$ can contribute.
There are at most $2^{K+j}$ candidate stage integers per block
and each $(q-1)^{-2}$ is at most $1/(4\cdot2^{2(K+j)})$.
One therefore multiplies the prefix polynomial by

$$
\sum_{h=0}^4\frac{m_h}{h!}(x+y+2xy)^h,\qquad
m_h=\sum_{j=0}^{\infty}\frac{(j+1)^h}{2^j}
\quad(m_0,\ldots,m_4)=(2,4,12,52,300),
$$

sums its capped coefficients, and multiplies by $3/2^{K+1}$.
This includes every large stage and order and needs no prime
density assumption.

## Certified total

| Contribution | Upper bound (exact rounded integer over $10^{15}$) |
|---|---:|
| Base-only hits | 569444984779096 |
| Known head pairs with transverse intersections | 210631984244394 |
| Head pairs involving orders above $T$ | 144960464384754 |
| All larger stages | 8498910845018 |
| **Total** | **933536344253262** |

The upper bound is less than 1, leaving at least $0.066463655746738$
mass outside the cover under the **distorted** measure. Two controls
fail the strict test as expected: replacing transverse pair bounds
by the old ones gives $1.120487530117132$, and replacing the exact
complement by the coarser doubling bound gives $1.280150152339172$.
The replay was also run with undefined-behavior sanitization.

## Unrestricted benchmark: summability is not the obstruction

Without the support cap the full polynomial sum is the Euler
product of $1+2w_r+z_r$, namely
$1+6/(r-1)+4/(r-1)^2$ at $r$. Summability can be proved without an
asymptotic for primes: for $n=2^j$, the primes in $(n,2n]$ divide
$\binom{2n}{n}\le4^n$, so there are at most $2n/j$ of them. For
$n\ge4$, each log Euler factor in that block is at most $7/n$.
The product up to $q$ is therefore $O((\log q)^{14})$ using the
harmonic sum of the dyadic log bounds. After division by $(q-1)^2$
the series converges. This proves no numerical smallness. In the
uncapped pilot, charging the out-of-prefix orders indiscriminately
against the full ordered-pair sum was by itself much larger than 1.
Even after splitting the exact complement into cross pairs and pairs
of two missing rows, the floating-point pilot already charged about
1.04 in missing-order terms by stage 127 at the same $T$.
This diagnostic is an overcount in a proposed certificate, not a
lower bound on the second moment or evidence of an actual cover.
No unconditional density of the full-order primes is used.
