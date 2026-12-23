# Full joint orders: a stage-gap exclusion and tail diagnostics

The gap assumption is removed for the same full-order family in the
[weighted full-order proof](PRIMITIVE_FULL_JOINT_ORDER.md).

Write $P^+(e)$ for the largest prime divisor of an integer $e>1$.
In any finite pure cover for Erdős #203 formed entirely from primes
$p>3$ of full joint order $e_p=p-1$, there must be a row with
$P^+(e_p)$ in each of the intervals

$$
(97,24000],\qquad (127,100000].
$$

The two rows need not be distinct. Equivalently, forbidding either
interval for the *largest* prime divisor is enough to exclude a cover.
These are exclusions for pools that may include arbitrarily large
orders and arbitrarily large prime divisors; the hypothesis is not
smoothness. They are not an exclusion of all full-order covers.

Replay from the repository root:

~~~sh
python3 -S -O erdos-203/combined-screen/tools/verify_primitive_stage_gap.py
~~~

The replay uses the small-stage/base bounds of the
[127-smooth wheel certificate](PRIMITIVE_RESIDUE_WHEEL.md).
With its mode 4 (mod 840) and census cutoff $16{,}000{,}000$, the
upper bounds through stages 97 and 127, including the base, are
respectively $0.9082397180516675$ and $0.9664118319554161$.
Replay those head bounds with the wheel executable as
`/tmp/erdos203_wheel 16000000 127 4`; the line for 97 prints the
head before adding the base, and the last line includes the base.

## Proof of the tail

Use the [BBMST distortion method](https://arxiv.org/html/2211.01417#S3)
for the remaining stages. If the current uniform fibre coverage is
$\alpha$, and the chosen threshold is $\delta$, the conditional
density is bounded by $\lambda=(1-\delta)^{-1}$ relative to uniform.
The mass assigned to the covered part is
$(\alpha-\delta)_+/(1-\delta)$, so the stage charge is bounded by
$\mathbb E\alpha^2/[4\delta(1-\delta)]$. The conditional kernels preserve
all earlier marginals. If a stage has no hits, set its kernel to
uniform instead. Its charge is zero and its multiplier is 1,
even if that coordinate occurs as an earlier factor in other rows.

For a head endpoint $H$ and a gap endpoint $G$, keep $\delta=1/2$
for $q\le H$. Under the stage-gap assumption, use the uniform
kernel for $H<q\le G$, and use $\delta=3/10$ for $q>G$. The latter
stages have $\lambda=10/7$ and charge multiplier $25/21$.
The small-stage proof is unchanged: later kernels preserve its mass.

At an earlier prime $r\ge5$ at which the conditional inflation
is $\lambda_r$, the ordered-pair factor for all valuations is

$$
1+\lambda_r\left(\frac{2}{r-1}+\frac{r+1}{(r-1)^2}\right)
=1+\lambda_r\frac{3r-1}{(r-1)^2}.
$$

The middle two possibilities are that just one row uses $r$;
if both do, there is a single multiplier on the intersection
with valuation $\max(d,d')$. Integrating earlier coordinates from
last to first gives the product of their local factors without
requiring independence under the distorted measure. At the current
prime the two powers contribute $1/(q-1)^2$. The uniform base pair
sum is 6, using the restrictions $a\ge1$ and $24\nmid e$, as in
the [two-coordinate proof](PRIMITIVE_TWO_ODD_COORDINATES.md).
Here the rest of the residue wheel can be omitted, since it can
only decrease the tail bound. Each tuple represents at most one
prime because $p=e+1$.

Consequently the stage charges above $G$ are bounded by

$$
\frac{150}{21}\sum_{q>G,\ q\ {\mathrm{prime}}}
   \frac{1}{(q-1)^2}\prod_{5\le r<q,\ r\ {\mathrm{prime}}}
   \left(1+\lambda_r\frac{3r-1}{(r-1)^2}\right).
$$

Sum through $N=2^{24}$ by exact integer upward rounding.
For $n=2^j$, $j\ge24$, the primes in $(n,2n]$ divide
$\binom{2n}{n}\le4^n$, so there are at most $2n/j$ of them.
The log factor for each such $r$ is at most
$(10/7)(3+2/n)/n$. The whole block thus grows the prefix
product by at most $A=36/25$, since the exponent is at most
$9/25$ and

$$
\exp(x)\le 1+x+\frac{x^2}{2(1-x/3)}\quad(0\le x<3).
$$

The factorial bound underlying this inequality is $k!\ge2\cdot3^{k-2}$
for $k\ge2$. Each stage in the block has $(q-1)^2\ge n^2$.
The first block after $N$ contributes at most
$(150/21)P_N(2/(24N))A$, where $P_N$ is the prefix Euler product
through $N$. The block majorants decrease by a ratio at most $A/2$.
Multiplying by $(1-A/2)^{-1}$ covers all later stages, without
putting a maximum prime divisor or order in the theorem.

All numbers below are upward integer bounds in units of $10^{-16}$:

| Head $H$ | Gap endpoint $G$ | Head and base | Finite tail | Analytic tail | Total |
|---:|---:|---:|---:|---:|---:|
| 97 | 24000 | 9082397180516675 | 853226081744581 | 32246310436149 | 9967869572697405 |
| 127 | 100000 | 9664118319554161 | 296804193545107 | 31953975945566 | 9992876489044834 |

Both totals are strictly below $10^{16}$. Each contradicts a cover
without a row in the selected interval. The control retaining an
inflation factor 2 in the gap gives an upper estimate above 1 for
each case and does not certify either exclusion. A separate odd-only
sieve agreed on all 1,077,869 primes at least 5 up to $N$ and
reproduced the four tail components in a floating-point cross-check.

## Which proposed improvements help?

**Rankin.** The tilt inequality is valid, but in the shared-prime
part the tilted local weight is
$r^{\eta(d+d')-\max(d,d')}$. It is not obtained simply by replacing
$r^{-1}$ by $r^{-(1-\eta)}$ in the old pair factor. Splitting by
minimum and gap gives ratios $r^{2\eta-1}$ and $r^{\eta-1}$; in
particular the diagonal forces $\eta<1/2$ for this majorant.
A floating-point pilot retaining the mod-120 filter/base geometry,
through stage 127 with cutoff $16{,}000{,}000$, gave about 68.61
for the direct whole-Euler Rankin majorant at $\eta=1/4$, and
0.965 at $\eta=0.08$. Both are worse than the exact two-missing-row
charge of 0.14335. These pilots do not rule out a tilt applied only
after taking more of the exact complement.

**Cubic.** At $\delta=1/2$, the cubic charge multiplier is $32/27$.
The full-support third-moment Euler factor at an earlier prime
$r$ is

$$
1+\frac{14}{r-1}+\frac{24}{(r-1)^2}+\frac{12}{(r-1)^3}.
$$

Indeed the local possibilities of one, two, and three active rows
use respectively the geometric sums of $r^{-d}$,
$r^{-\max(d_1,d_2)}$, and $r^{-\max(d_1,d_2,d_3)}$, with a
single distortion factor 2 on each nonempty support. The
current-prime denominator improves to $(q-1)^3$ but the earlier
Euler product grows much more quickly. An unrestricted numerical
comparison (no wheel in either bound) found no stage up to
$2^{21}$ at which this cubic majorant beat the quadratic one.
This is not a claim about sharper, filtered cubic moments.

**Mod 7.** The test $e\not\equiv6\bmod7$ is valid for the odd
stages, since the exceptional row $p=7$ is base-only. The residue
monoid when adjoining it has **seven**, not six, residue classes
on the mod-7 axis: the zero class comes from orders divisible
by 7 and must remain. There is no automatic 30% reduction in
the pair bound; the row residues are not sampled uniformly.

At the same census cutoff 16 million through stage 127, the exact
upper bounds for the two-missing-row term change from
$0.1433482844537151$ (mod 120) to $0.1200346251389219$ (mod 840),
a reduction of about 16.3%. The known/missing term also decreases
from $0.0696523836261568$ to $0.0640290511440836$. The genuine
census stays at 35,749 while the wheel-admissible tuples in the
prefix drop from 141,326 to 125,048. These savings strengthen the
head, but they do not by themselves close the full-support problem:
the stage-gap proof spends the small head reserve on the far tail
and explicitly assumes the intermediate charges are absent.
