# Full joint order together with *odd* order at index two

**Claim and boundary.** Write $e_p=|\langle 2,3\rangle\bmod p|$ and $h_p=(p-1)/e_p$ for $p>3$.
There is no finite pure cover, or standard polynomial-coset hybrid cover,
using only $h_p=1$ and $(h_p=2,\ e_p\ \text{odd})$. Thus a cover in these
models must include a prime of index at least three **or** an index-two
prime of even joint order (then $p\equiv1\bmod24$ and $12\mid e_p$). There is no bound on the size of either permitted
family or on the orders, but this does **not** exclude all index-two covers.
There is no conclusion about other ways of proving compositeness in Erdős #203.

This is a mathematical reduction with a reproducible integer certificate, not
a Lean proof or independent external review. It uses the
[full-order wheel and infinite suffix](../../combined-screen/notes/PRIMITIVE_FULL_JOINT_ORDER.md),
[unit-shift bound](../../combined-screen/notes/PRIMITIVE_UNIT_SHIFTS.md),
[conditional deletion](../../combined-screen/notes/PRIMITIVE_CONDITIONAL71.md),
[saturated transport](../hybrid-saturation.md) and
[off-base accounting](../four-nonfull.md). Changes to those arguments are detailed below.

## Replay

Run from this directory with a C++17 compiler supporting signed 128-bit
integers and Python 3.10+:

~~~sh
sh replay.sh
~~~

The shell command writes two prime-first tables, binaries and a fresh
wheel log to a printed temporary directory. No third-party packages are
needed. The two TSV files contain $(p,e_p)$, ordered by prime, including
the three reference-deleted rows. The Python checker pins the inputs,
replays the suffix, recomputes a subset of known pairs in rational
arithmetic and checks the final inequalities. To rerun only this last
layer, use **python3 -B -S check_odd.py .. RUN_DIRECTORY**. File hashes
are regression checks, not proof of the mathematical estimates.

The C++ source is retained from the project's earlier fixed-schedule
diagnostic, itself adapted from the repository's full-order wheel at
[d4597fd](https://github.com/tuanngocfun/open_solving/commit/d4597fdf43f03af44c96cf48bbca7fa2e7794646).
The diagnostic alone does not pass; the new argument is the restriction
of known-pair charges below. This run uses the fixed suffix threshold
$3/10$ throughout all stages above 499, not a fitted suffix.

## Two order types and the analytic complement

For index two, the generated subgroup is the subgroup of squares.
Quadratic reciprocity forces $p\equiv1,23\bmod24$. Odd $e=(p-1)/2$
requires $p\equiv23\bmod24$, hence $e\equiv11\bmod12$. This branch
contributes no 2- or 3-primary equation. It has at most one prime
$p=2e+1$ per odd order; for the even orders in our family the only
possible prime is $p=e+1$. Thus the original even-order wheel is
supplemented by a **single** base tuple $(a,b)=(0,0)$ with residue
$s\equiv11\bmod12$, $s\not\equiv2\bmod5$, $s\not\equiv3\bmod7$.
The last two conditions exclude divisibility of $2s+1$ by 5 or 7.
All mixed ordered pairs are retained; when one row is odd the
mod-2 transverse factor is $2^{-\min(a,a')}=1$.

The same nonnegative mod-840 convolution works on all 280 odd residues
coprime to 3, including nonunits. Even allowing all $a,b\ge0$, the
omitted maximum-valuation pair mass above $a=64$ or $b=42$ is at most
$798/2^{65}+792/3^{43}<10^{-16}$, by summing $(2j+1)r^{-j}$ in
each coordinate. The omitted column bound with one fixed row is at
most $3/2^{65}+3/3^{43}<10^{-16}$. These are covered by the one-unit
upper-endpoint allowance at scale $10^{16}$.

At each stage $q$ retain all raw wheel orders $P$ through $16,000,000$
for $5\le q\le127$, through $4,000,000$ for $131\le q\le499$, and none
thereafter. The prime-first census gives 35,749 and 29,589 full-order
rows and 4,422 and 6,282 odd-index-two rows in the two bands.
Of the 260,020 raw rows, 76,042 are genuine before the reference
deletions. The wheel verifies these by order-first maximal-proper-divisor
tests. The independent census reduces the individual orders of 2 and
3 and checks their lcm. The base-only rows remain the old 14 plus
the unchanged geometric upper remainder.

In the C++ **ban-three** mode, 23, 47, 71 are **allowed primes**, but
their hits have mass zero by the following reference construction.
Their orders are respectively 11, 23 and 35. Remove the first two
lines at 11 and 23, and remove the mod-7 line of 71 only when its
mod-5 condition holds. Empty or absent hits use dummy lines through
the origin. Relative to the ordinary uniform bounds, at $r=11,23$
use $(r/(r-1))^2$ at stage $r$ and $r/(r-1)$ once for each later
pair constraining $r$. At 5 the schedule has $\delta_5=1/5$, so the
trigger bound is $b=\lambda_5/5=1/4$, not the old $20/71$. Set $t=1$
when either row constrains 5 and $t=b$ otherwise. Use multiplier
$1+13t/36$ at stage 7, and $1+t/6$ at later stages constraining 7.
These are the conditional proof's reverse-integration bounds: drop
the extra trigger condition if 5 is already constrained, and use its
conditional probability bound otherwise. They require no independence
of the two coordinates.

Let $A\subseteq P$ be the 76,039 genuine rows left after these three
reference deletions (counts aggregated over stages), and $R$ the
complement of **all** of $P$ in the analytic wheel. With $D$ the
analytic ordered-pair majorant and $\Omega=P\cup R$, the known sum
is the geometrically improved sum on $A^2$. Add only

```math
2[D(A,\Omega)-D(A,P)]+D(\Omega,\Omega)-2D(P,\Omega)+D(P,P).
```

This equals $2D(A,R)+D(R,R)$. The three rows stay in $P$ and do not
re-enter $R$. Hence there is no second subtraction of their masses.
The same caps and flags are used throughout these signed differences.
The shift after 997 preserves both 5 and 7 flags. The $192^2$
unit-shift envelope is $2320848530164370775/10^{16}$ at $(191,191)$.
The head through 997 and the two scalar suffix numerators at the same
scale are 10116350885559759, 654161960222045 and 2999888821167:

```math
B=10773512734602971/10^{16}>1.
```

## Restricted charges

The hybrid reduction permits deleting the *whole* inverse image of
each active odd origin before distortion. Both types are saturated
at every odd divisor of their orders. On a saturated index $r^j$
row the new single mass is $r^{1-j}/(r+1)$, transverse intersections
are empty and nontransverse pairs are bounded by the smaller single.
This is domination of the old **majorants**, not actual pair measures.
On reference-deleted fibres at active coordinates the forbidden line
already contains the origin. On untriggered mod-7 fibres use just the
origin deletion if active. At 5 the trigger bound remains valid.
The fourth-power cell, if present, is subsumed by the genuine or dummy
$p=5$ base row of target $-1$.

For each genuine ordered known pair with both orders at most 50,000,
use its exact original geometric upper weight **including** the
reference modifiers above. There are 2,658 rows and 112,036 such
same-stage ordered pairs; the order-first subset is compared exactly
to both prime-first tables. The base-union complement is an
unnormalized indicator in the pointwise second-moment estimate.
The earlier odd caps are uniform in the base; hence restricting the
base saves a fraction of the entire pair majorant. Only these known
pairs are tightened; neither the analytic complement nor suffix is
tightened.

For noncubes, use the six-anchor union of size $x$ modulo 144, with
$y$ its smaller intersection with a parity class of $k$. Skip pairs
with two different mod-2 directions. The remaining disjoint deductions
adapt the [off-base proof](../four-nonfull.md):

* $V$: both rows odd, hence no base restriction. Save fraction $x/20736$.
* $J$: maximum 2-primary index 2 and no 3 equation. The retained
  equation fixes $k$-parity (verified for each pair); save $2y/20736$.
* $U$: otherwise the retained 2-direction is transverse to 5. Keep
  the stronger 2 equation if two occur. Save one quarter by intersection
  with the 5-anchor; the quarter is already included in $U$.
* $H$: remaining 2-direction parallel to 5 and the present 3-directions
  either empty or a single direction transverse to 7. Keep the stronger
  equation at each constrained base coordinate. Save one sixth by
  intersection with the 7-anchor, included in $H$.

When only one row supplies an equation, that equation is retained.
All drops preserve the relevant maximum-index majorant. If underlying
offsets are inconsistent, zero mass is bounded by the same restricted
majorant. At scale $10^{12}$ the downward floors of $J,U,H,V$ are
41690668624, 29718507224, 8650797807 and 7400988846, respectively.
Below use those lower-rounded values. Enumeration of 124,416 translated
anchor configurations gives

```math
\min\left(\frac{953}{1728}-\frac{x}{20736}
 +\frac{2yJ+xV}{20736}+U+H\right)=\frac{21077784551483}{259200000000000}
```

at $(11080,5428)$. Translation only enumerates anchor sizes and the
minimum over parity classes; it does not translate the algebraic loci.
The noncube upper bound is therefore
$201696613694864069/202500000000000000<1$.

For cubes do not use the preceding minimum. Replace the base cost
$569444984779096/10^{15}$ by the [cube star bound](../hybrid-saturation.md)
$15870684463/30958682112$. Restrict the selected stage charges only
outside the 5-anchor. Since it involves just the 2-part, a quarter
of the $J$ and $V$ majorants and the already quarter-weighted $U$
are saved even on the punctured 3-base. Do not use $H$. The result is

```math
B-\frac{569444984779096}{10^{15}}+\frac{15870684463}{30958682112}
 -U-(J+V)/4
=\frac{4622618823926511679687}{4723920000000000000000}<1.
```

These deductions are separate from the base count; neither branch
uses a second copy of any earlier off-base saving.
