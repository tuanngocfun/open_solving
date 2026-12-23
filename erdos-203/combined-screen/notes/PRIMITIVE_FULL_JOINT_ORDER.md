# Full joint orders alone cannot give a finite pure cover

**Theorem.** No finite pure covering system for Erdős #203 can use
only primes $p>3$ with

$$
e_p=\operatorname{lcm}(\operatorname{ord}_p(2),
                         \operatorname{ord}_p(3))=p-1.
$$

There is no bound on the orders, their smoothness, how many prime
coordinates occur in an order, or the size of the cover. This theorem
concerns the finite pure-cover model, not every possible reason that
all terms in Erdős #203 might be composite. It does not settle #203.
It does not assert an analogous statement for hybrid covers.

See [the sharper unit-shift replay](PRIMITIVE_UNIT_SHIFTS.md) for a
smaller numerical bound and a restricted mixed-index corollary.

## Replay

~~~sh
g++ -std=c++17 -O3 -Wall -Wextra -Werror \
  erdos-203/combined-screen/tools/verify_primitive_residue_wheel.cpp \
  -o /tmp/erdos203_weighted_wheel
python3 -S -O erdos-203/combined-screen/tools/verify_primitive_full_order_tail.py \
  /tmp/erdos203_weighted_wheel
python3 -S -O erdos-203/combined-screen/tools/check_primitive_full_order_census.py
~~~

All uses of the schedule and coverage inequalities in this replay
are by directed fixed-point integer operations and exact fractions.
The optimization used to *find* the schedule is not a step in its
verification.

## Setup and the finite head

For any finite proposed pool use a finite CRT exponent torus, the
uniform distribution on its 2,3-primary base, and increasing largest
prime-factor stages $q\ge5$. Each nonempty hit is the preimage of a
point under the joint multiplicative character and has primary
cosets of exactly the corresponding indices. Empty hits can be
omitted. Every torus point has nonnegative representatives.

Use the [BBMST distortion kernel](https://arxiv.org/html/2211.01417#S3).
A uniform fibre covered to fraction $\alpha$ receives a probability
kernel of density at most $\lambda_q=(1-\delta_q)^{-1}$ relative
to uniform. The new mass of the stage union in that fibre is
$(\alpha-\delta_q)_+/(1-\delta_q)\le\alpha^2/[4\delta_q(1-\delta_q)]$.
Later kernels preserve this mass. On any earlier odd coordinate the
pair intersection costs at most **one** density multiplier, and the
uniform bound is the reciprocal of the largest index there, unless
the directions are known transverse. Integrate these earlier
coordinates in reverse order; unconstrained coordinates contribute
1, not their inflation factor. The base intersects according to the
same primary-index rule with no distortion.

For $q\le499$, use the explicit rational thresholds (percent units)
in [the frozen schedule](../data/primitive_weighted_schedule.tsv).
The wheel is the [same mod-840 wheel](PRIMITIVE_RESIDUE_WHEEL.md).
It retains residues divisible by 5 or 7 and derives the mod-2
direction from the mod-24 order class, including for unknown rows.
If two known rows are transverse at 3 or at a shared earlier
odd prime at most 53, use the sharper determinant bound there.
The geometric sums for each earlier odd prime use $\lambda_r$
instead of the constant 2. A fixed row and the full ordered-pair
analytic sum use this same multiplier.

In a stage $q$, let $P$ be the wheel-admissible tuples of orders
at most 16 million if $q\le127$, and at most 4 million otherwise.
Let $A\subseteq P$ be the genuine full-order rows and let $R$ be
the entire tuple complement, including all larger orders. For the
analytic pair majorant $D$, let $L$ denote its total and $L(U)$ its
row sum over $U$. The stage second moment is bounded by the
improved known-pair contribution plus

$$
2\bigl(L(A)-D(A,P)\bigr)+L-2L(P)+D(P,P).
$$

This is $2D(A,R)+D(R,R)$; the same filter, thresholds and analytic
geometry are used on both sides of each subtraction. The finite
head therefore includes the tails in **order** at all these stages.
It is not an assumption that the only usable primes are listed.

A separate prime-first census, finding the orders of 2 and 3
separately by successive prime division, found 35,749 full-order
rows at stages through 127 and 29,589 at stages 131–499. It also
found the 14 base-only rows. The head includes the previously
verified $569444984779096/10^{15}$ base-only bound, from the forest
of guaranteed base intersections.

## Why the far stages do not require a worst-case residue bound

Here $Q=499$. Let $M(s,t)$ be the nonnegative residue matrix for
all **earlier** odd contributions through $Q$, at the actual
thresholds used through $Q$. This is the state after multiplying
the local pair factors through $r=Q$ inclusive. It does not
include the base or any current-stage factors. Let $B(s,t)$ be
the base pair matrix, with the wheel's admissibility and mod-2
geometry imposed at odd-product residues $s,t$. Its entries
are bounded as in the wheel proof, with exact geometric base
remainders. Both matrices index the odd residues coprime to 3
modulo 840, including the nonunits at 5 and 7.

Every **future** local factor acts on the matrix as a nonnegative
linear combination of residue translations
$(s,t)\mapsto(us,vt)$ with $u,v$ units modulo 840. The same holds
for the positive powers of the current prime of a future stage.
Each such map preserves the ordered pair
$(\gcd(s,35),\gcd(t,35))$ and permutes the entries inside its block.
Thus the rearrangement inequality gives one uniform envelope

$$
E_Q=\sum_{\text{gcd blocks }J}\sum_i
       B^{\uparrow}_{J,i}M^{\uparrow}_{J,i},
$$

where the up-arrows sort the lists of coefficients independently
within each block. For rigor the code sorts the integer **upper**
endpoints. Those sorted products bound the inner product under
every permitted translation, even if not every sorted matching
is attainable. Taking a nonnegative combination of translations
then costs only its total mass. In particular, taking the
envelope does not require tracking more residue stages or
assuming eventual equidistribution.

For $q>Q$, choose $\delta_q=3/10$. The future earlier-prime
local factor has total mass

$$
1+\frac{10}{7}\frac{3r-1}{(r-1)^2},
$$

because the one-row and shared-row valuation sums have weights
$\lambda_r/(r-1)$ and $\lambda_r(r+1)/(r-1)^2$,
respectively. The current factor has total mass $1/(q-1)^2$.
Crucially, the factor through $Q$ is already inside $E_Q$ and
is not included again. Thus the later stage charges are at most

$$
\frac{25E_Q}{21}
\sum_{\substack{q>Q\\q\ {\mathrm{prime}}}}
\frac{1}{(q-1)^2}
\prod_{\substack{Q<r<q\\r\ {\mathrm{prime}}}}
\left(1+\frac{10}{7}\frac{3r-1}{(r-1)^2}\right).
$$

Every stage above 499 is allowed, including all the formerly
forbidden intermediate stages. The sum through $2^{24}$ uses
integer upward rounding. For all higher stages the
[dyadic binomial bound](PRIMITIVE_STAGE_GAP.md) applies to this
same scalar product. For a block $(2^j,2^{j+1}]$ with $j\ge24$,
the total product growth is at most $36/25$ and there are at
most $2\cdot2^j/j$ prime stages. Hence the block majorants are
bounded by a decreasing geometric series of ratio $18/25$.
There is no omitted infinite residual.

## How the nonconstant schedule was selected

For selecting thresholds numerically, write a surrogate stage
second-moment bound as $a_q P_q$ with a scalar prefix Euler
product $P_q$ and fit $a_q$ from trial wheel data. For a fixed
suffix charge per unit prefix $V$, the scalar model minimizes

$$
\frac{a_q}{4\delta(1-\delta)}
+\left(1+\frac{b_q}{1-\delta}\right)V,\qquad
b_q=(3q-1)/(q-1)^2.
$$

Its interior minimizer is
$\delta=1/(1+\sqrt{1+4b_qV/a_q})$; the recurrence searches the
neighboring percent-grid choices backwards. This optimizes the
separable surrogate, not the true changing residue matrices.
The certificate uses the resulting frozen rational choices
and **recomputes** the actual residue matrices and all the
complement terms. The theorem is not sensitive to any claim of
optimality of the selected schedule.

## Certified inequality

The exact orbit envelope is $1449762354133843461/10^{16}$.
The head contains 224,805 wheel-admissible candidates, of which
65,338 are genuine rows in the mixed-cutoff census.

| Component | Upper numerator at denominator $10^{16}$ |
|---|---:|
| Base and stages through 499 | 8943889004910840 |
| Stages above 499 through $2^{24}$ | 939170575763649 |
| All stages beyond $2^{24}$ | 2892699398841 |
| **Total** | **9885952280073330** |

The total is less than $10^{16}$, contradicting union mass 1
for a cover. The reserve is under the chosen distorted
probability, not natural density on the exponent lattice.

## External audit targets

1. Replay the weighted head and separately check that the output census
   matches the prime-first calculation. In the pair complement, the
   schedule must change the full sum, row sums and both finite pair
   sums consistently; applying it just to the known pairs is invalid.
2. Check that all primes after 499 are units modulo 840 and that both
   ordered gcd flags are retained. The sorted prefix envelope already
   contains every local factor through 499, but no current-stage factor
   and no base-only charge.
3. Check the integer roundings in the complement subtractions and in
   the infinite dyadic bound. The base-only union is charged once.
