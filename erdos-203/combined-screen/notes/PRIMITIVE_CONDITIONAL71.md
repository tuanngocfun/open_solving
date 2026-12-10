# Conditional deletion of 71 and two necessary exceptions

**Theorem.** Every finite pure covering system for Erdős #203 contains
at least two primes \(p>3\) with joint order
\(e_p=\operatorname{lcm}(\operatorname{ord}_p(2),\operatorname{ord}_p(3))<p-1\).
No bounds on the orders, smoothness, index, or cover size are imposed.
This does not exclude all covers of index at most 2 and does not
settle Erdős #203.

The [unit-shift replay](PRIMITIVE_UNIT_SHIFTS.md) rules out zero
non-full-order rows and shows that 71 is the only possible prime
when exactly one row is non-full-order. We rule out that remaining
case below.

## Fibre modification and correlation-safe majorants

Use the same finite CRT exponent torus, uniform 2,3 base, frozen
thresholds and BBMST kernel as the [full-order proof](PRIMITIVE_FULL_JOINT_ORDER.md).
Since \(e_{71}=35\), a nonempty exceptional hit is the conjunction
of the two primary affine lines \(L_5,L_7\) modulo 5 and 7.
Indeed the character for either coordinate has order equal to that
prime and is surjective onto its cyclic image. On stage 7, if
\(x_5\in L_5\), restrict the reference uniform fibre to the complement
of the lift of \(L_7\), then apply the usual stage-7 distortion on
that reference measure. Otherwise leave the reference fibre uniform.
The reference density cap on the altered fibre is \(c=7/6\), since
the lift has fraction \(1/7\) regardless of the CRT lift exponent.
The exceptional hit now has probability zero, and every later
kernel leaves it zero. If its hit class was empty from the outset,
there is nothing to exclude beyond the full-order theorem.

Write \(b=\lambda_5/5=20/71\), not \(1/5\). For a pair of full-order
rows write \(s_r=1\) if at least one of their orders is divisible by
\(r\), and \(s_r=0\) otherwise. Set \(B(0)=b\) and \(B(1)=1\).
The following multiplies each original pair majorant, including the
same cap for both the analytic and geometrically tightened versions.
These multipliers do not assert independence of the 5 and 7 fibres.

* **Stage \(q<7\):** unchanged, because the later conditioning
  leaves all earlier marginals intact.
* **Stage \(q=7\):** on a triggered fibre, each current reference hit
  fraction is at most \(c\) times its uniform hit fraction. Their
  product costs at most \(1+(c^2-1){\bf1}_{L_5}\). When integrating the
  extra term at 5, if the pair already constrains coordinate 5
  drop the additional line condition, retaining the original
  intersection majorant. If not, the conditional probability
  of the line is at most \(b\), given the earlier coordinates.
  The pair multiplier is \(1+(13/36)B(s_5)\).
* **Stage \(q>7\):** integrate earlier coordinates backwards as
  in the original moment bound. If the pair does not constrain 7,
  its kernel integrates to 1 on every fibre. If it does, the new
  distorted kernel has density at most
  \(\lambda_7[1+(c-1){\bf1}_{L_5}]\) relative to uniform, so the
  existing primary intersection bound still holds with that
  factor in place of \(\lambda_7\). Integrate at 5 as above.
  The pair multiplier is \(1+s_7 B(s_5)/6\).

The pair correction remains valid when an order is divisible by
both 5 and 7, or when different rows in a pair constrain the two
coordinates. It does not use exact transverse intersections with
the deleted line; those could only improve this bound.

## Exact wheel and tail

The flags \(s_5,s_7\) are readable from the two odd product
residues modulo 840: multiplication by the omitted powers of 2
and 3 does not change either divisibility flag. The code applies
the same multiplier to the full analytic pair sum, the fixed-row
sum, and the finite pair summands being subtracted. For known
pairs it multiplies the tighter bound by the same factor. Thus
\(2D(A,R)+D(R,R)\) is still computed from the same weighted
analytic pair kernel. The original base-only bound is unchanged.

For the scalar suffix above 997, first multiply each entry of
the prefix pair matrix by \(1+s_7 B(s_5)/6\). Every later residue
shift is by a unit mod 840, so it preserves both flags. Therefore
the entire conditional cost is absorbed once by maximizing the
pairing of this modified prefix with the base matrix over the
same 36,864 unit shifts. All later scalar Euler factors and the
infinite dyadic bound are unchanged.

With the same mixed order census (224,805 raw orders and 65,338
genuine rows), the exact upper numerators at scale \(10^{16}\) are:

| Component | Upper numerator |
|---|---:|
| Base and stages through 997 | 9383737875504987 |
| Modified unit-shift envelope (not added) | 1940343052693009416 |
| Stages above 997 through \(2^{24}\) | 546911441467194 |
| All stages beyond \(2^{24}\) | 2508053997212 |
| **Total** | **9933157370969393** |

This is less than \(10^{16}\). The modified measure avoids the
exceptional row and assigns the union of all full-order rows
mass at most \(0.9933157370969393\), proving the theorem.

## Finite reduction for exactly two exceptional rows

Under the base unit-shift measure a single non-full-order row of
order \(e\) costs at most \(w(e)\) from the preceding proof.
Running its GCD census at the lower cutoff \(w(e)\ge 7/250\)
finds only 23, 47, 71 and 431. The last has \(e=43\), index 10
and \(w(43)=100/3569\). Thus for every row other than 23, 47
and 71, the unmodified measure leaves a gap of at least
\[
1-0.9705983506762959-100/3569 > 69/50000.
\]
For those three specific primes the corresponding modified
measure also leaves at least \(69/50000\), by the exact
line-deletion and conditional certificates. In each case the
modification increases the uniform density cap on at most one
coordinate, by at most \(7/6\). Under the chosen measure, a
second exceptional row still costs at most \((7/6)w(e)\).

If a finite pure cover has **exactly two** non-full-order primes,
apply this argument in both orders. Each of their orders must
satisfy \(w(e)\ge(6/7)(69/50000)\). Since
\(10/7\le 5^{1/4}\), each odd multiplier is at most \(r^{1/4}\),
so \(w(e)\le e^{-3/4}\). The resulting exact integer order cutoff
is **7993** for each prime.

The exact weight test leaves 1,264 orders up to 1,925. At each
one, start with \(G_e=\gcd(2^e-1,3^e-1)\) and remove every prime
power whose prime divides \(G_{e/r}\) for any prime \(r\mid e\).
This strips the proper-order primes. Also strip every prime
dividing \(e+1\), since a remaining prime of order \(e\) can
divide \(e+1\) only if it is the full-order prime \(e+1\) itself.
This uses repeated GCD division, before any factorization.
The residuals give **145 primes at 141 orders**, with maximal
order 1,595 and maximal prime 119,191. A separate prime-first
order scan agrees. Of the 10,440 unordered pairs in that list,
**309** pass both the original two-row mass test and every
available one-row-deletion mass test in either direction. For
the latter test an extra factor \(r/(r-1)\) is only charged if
the second row constrains the altered coordinate \(r\).
These are necessary screening tests, not constructions or
exclusions of the surviving pairs. See the [bounded projection pass](PRIMITIVE_TWO_EXCEPTION_PASS.md)
for the next screen of these 309 pairs.

## Replay

Run the preceding unit-shift verifier as well if checking the
reduction to 71 from scratch.

```sh
g++ -std=c++17 -O3 -Wall -Wextra -Werror \
  erdos-203/combined-screen/tools/verify_primitive_residue_wheel.cpp \
  -o /tmp/erdos203_weighted_wheel
python3 -S -O erdos-203/combined-screen/tools/verify_primitive_conditional71.py \
  /tmp/erdos203_weighted_wheel
```
