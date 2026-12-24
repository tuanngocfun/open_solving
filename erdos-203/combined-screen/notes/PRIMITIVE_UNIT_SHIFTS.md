# Full joint orders: sharper tail and a single non-full-order exception

This strengthens the arithmetic in [the full-order proof](PRIMITIVE_FULL_JOINT_ORDER.md).
It does **not** rule out all covers with joint-order index at most 2,
hybrid covers, or the original Erdős #203.

The [conditional-71 replay](PRIMITIVE_CONDITIONAL71.md) rules out the
remaining single-exception case and gives a finite census for two.

## Audit of the pinned full-order proof

At a fixed stage, the analytic full sum, fixed-row sums and finite
pair sums use the same pair majorant. The three code paths take the
same `lambda$r$` at an earlier supported coordinate: the local pair
factor, the fixed-row local factor, and the finite analytic pair
weight. The current stage factor is not distorted in these moments.
The extra 2D improvements at 3 and earlier odd primes apply only
to the surviving known-known term, not to a term being subtracted.
The raw loop enumerates each order once and full-order has at most
one candidate prime at each order. Diagonal and off-diagonal terms
receive weights 1 and 2 respectively within each symmetric square.
Thus, with the notation of the full-order proof, the subtractions
remove exactly the intended analytic terms. For nonnegative
differences the upper endpoint subtracts the lower endpoint, not
the upper endpoint, of the term being removed.

Multiplication by a unit mod 840 permutes **all** 280 odd residues
coprime to 3, not just the 192 units. It preserves both ordered
gcd flags with 35. Each power of a future stage prime is a unit,
including powers greater than 1. Consequently the blockwise
rearrangement bound covers every possible shift, and uses only
nonnegative coefficients. The prefix must include the last stage
prime exactly once before the scalar suffix begins.

## Sharper bound: maximize over actual unit shifts

Let $M_Q,B$ be the matrices in the full-order proof. Instead of
arbitrary reorderings within the gcd blocks, bound each future
translation by

$$
E_Q^{\mathrm{unit}}=\max_{u,v\in(\mathbb Z/840\mathbb Z)^\times}
      \sum_{s,t} M_Q(s,t) B(us,vt).
$$

The verifier enumerates all $192^2=36{,}864$ shifts (retaining
the nonunit states $s,t$); for each it sums products of upper
integer endpoints, then rounds upward. This can be substituted
directly into the scalar tail argument. At 499 alone it gives
a total upper bound of $0.9726408601985494$.

For the final replay use the same head through 499, then compute the
analytic wheel stages 503 through 997 with no additional finite
order table and threshold $3/10$. Compute $E_{997}^{\mathrm{unit}}$
from the resulting prefix; the maximum of the endpoint products
is attained at $u=v=401$. The later scalar product starts
strictly after 997. The dyadic proof above $2^{24}$ is unchanged.
The exact upper numerators at denominator $10^{16}$ are:

| Component | Upper numerator |
|---|---:|
| Base and stages through 997 | 9187214232445185 |
| Unit-shift envelope (coefficient, not added) | 1832097997297291055 |
| Stages above 997 through $2^{24}$ | 516401136014071 |
| All stages beyond $2^{24}$ | 2368138303703 |
| **Total** | **9705983506762959** |

## Restricted mixed-index corollary

For any finite proposed pure cover put its full-order rows into the
distortion construction, including any extra CRT coordinates needed
by the other rows. Use the same schedule, with uniform kernels at
stages with no full-order hits. The union of those full-order rows
has mass at most $0.9705983506762959$ by the certificate. An
additional row of joint order $e$, regardless of offset or index
$(p-1)/e$, has mass bounded above by

$$
w(e)=\frac{1}{e}\prod_{r\mid e,\ r\ge5}(1-\delta_r)^{-1},
$$

where $r$ ranges over primes. Integrate coordinates in reverse
distortion order. A constrained odd primary coordinate contributes
at most its uniform hit fraction times the kernel density cap;
an unconstrained coordinate integrates to 1. The uniform base
contributes the reciprocals of its exact primary indices. The
bound also holds when the class is empty. By the union bound,
any finite pure cover therefore needs

```math
\sum_{p:\,e_p<p-1} w(e_p)\ \ge\
\rho=\frac{294016493237041}{10^{16}}.
```

In particular, suppose **exactly one prime is not full-order**,
with no restriction on its index. Then that prime must be one of
**23, 47, 71**. Every multiplier is at most $10/7\le\sqrt r$
for $r\ge5$. Therefore $w(e)\le e^{-1/2}$, so it is enough to test
$e\le\lfloor\rho^{-2}\rfloor=1156$, exactly. Only 43 of those
integers meet $w(e)\ge\rho$; the largest is 55. For each of the 43
orders, factor $\gcd(2^e-1,3^e-1)$ by trial division. Check exact
joint order for each prime divisor, excluding the full-order rows.
The only surviving possibilities are $(p,e)=(23,11),(47,23),(71,35)$;
each has index 2. Membership in this list is **necessary**, not
sufficient for such a cover to exist.

### Eliminating 23 and 47 by deleting one line

When the only non-full-order row has $e=r$ prime, its hit class
is the lift of one affine line mod $r$. At stage $r$, begin with
the uniform fibre **off** that line before applying the same
distortion kernel. Then the exceptional row has mass zero.
This also works if its class was empty, by deleting an arbitrary
line. Put $c=r/(r-1)$. The new reference density relative to
uniform is at most $c$, so $\alpha'\le c\alpha$ at that stage.
The quadratic charge grows by at most $c^2$. The conditional
density cap at the earlier coordinate $r$ in any later
second-moment bound grows by at most $c$ (one factor per
coordinate, not per row of a pair). Earlier charges do not change.
Consequently an upper bound for the modified full-order union is
the original total plus $(c^2-1)$ times the original bound at $r$
and $(c-1)$ times the original bound strictly after $r$.
Compute these two original charge bounds by subtracting the
lower endpoints of the relevant **charge majorant** prefix
intervals, not lower bounds on actual mass.

| Sole exceptional prime | Order $r$ | Modified upper bound |
|---|---:|---:|
| 23 | 11 | 0.9971685603074600 |
| 47 | 23 | 0.9794970318103465 |

Thus **if a finite pure cover has exactly one non-full-order
prime, that prime must be 71**, with order 35 and index 2.
This is not a claim that any cover using 71 exists. Deleting the
mod-7 projection alone with the same coarse adjustment gives an
upper bound greater than 1. The remaining row is supported on
two coordinates (5 and 7); forbidding its mod-7 line only over
the forbidden mod-5 line is a possible next refinement.

For index 2 alone, $H_p$ is the unique index-2 subgroup, so both 2
and 3 are squares mod $p$. Quadratic reciprocity gives $p\equiv1,23\pmod{24}$, equivalently $e\equiv0,11\pmod{12}$ since $p=2e+1$.

For a general index-≤2 extension, residue filters for $p=e+1$
and $p=2e+1$ differ. The index-2 branch has odd orders and permits
two distinct prime rows at some orders shared with the index-1
branch (for example, $e=36$ at $p=37$ and $p=73$). When the
index-2 order is even its mod-2 direction comes
from $2^{(p-1)/4},3^{(p-1)/4}\pmod p$, not from the existing
full-order lookup. A mixed second-moment calculation must carry
both row types, including the mixed pair terms. The mass-budget
corollary is not a substitute for that calculation.

## Replay

```sh
g++ -std=c++17 -O3 -Wall -Wextra -Werror \
  erdos-203/combined-screen/tools/verify_primitive_residue_wheel.cpp \
  -o /tmp/erdos203_weighted_wheel
python3 -S -O erdos-203/combined-screen/tools/verify_primitive_unit_shifts.py \
  /tmp/erdos203_weighted_wheel
```
