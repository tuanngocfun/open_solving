# An infinite order family excluded by a single-coordinate fibre argument

**Theorem.** No finite pure covering system for Erdős #203 can use
only primes \(p>3\) satisfying both of the following:
1. \(e_p=\operatorname{lcm}(\operatorname{ord}_p 2,\operatorname{ord}_p 3)=p-1\);
2. \(e_p\) has at most one distinct prime factor \(q\ge5\).

The conditions permit arbitrary powers of \(2,3,q\) and arbitrary
\(q\). The bound is on the family of permitted orders, not on how many
primes a proposed cover uses or how large its orders can be. In particular,
any finite pure cover must use either a non-full joint order \(e_p<p-1\)
or an order divisible by two distinct primes at least five. This does not
exclude all full joint orders, prove a hybrid theorem, or solve #203.

~~~sh
python3 -S -O erdos-203/combined-screen/tools/verify_primitive_one_odd_coordinate.py
~~~

## Reduction to the 2- and 3-primary base

Fix an arbitrary finite prime set and arbitrary hit offsets, allowing
empty hits. Use a finite CRT exponent torus including all their orders
and 36. First choose the 2- and 3-primary part \(X\) uniformly. A hit
with \(e_p=gq^r\), \(g=2^a3^b\), is a product of a base coset of
index \(g\) and a \(q\)-primary coset of index \(q^r\). This follows
from the surjective character \((k,\ell)\mapsto2^k3^\ell\) to the
cyclic group it generates. Let \(\alpha_q(X)\) be the fraction of
the \(q\)-coordinate covered by all active hits of this type. Only
a base with \(\alpha_q(X)=1\) is unusable for that coordinate.

If \(X\) avoids the 2,3-only hits and satisfies \(\alpha_q(X)<1\)
for every \(q\), choose an escaping \(q\)-coordinate separately for
each \(q\). The choices are compatible by CRT because each hit
uses at most one coordinate outside the base. This is a simultaneous
choice of one good base, not an inference from separate existence
statements and not a claim about density on the full torus. The
second-moment fibre estimate is in the spirit of Lemma 4.1 of
[Duan et al.](https://arxiv.org/abs/2611.03290); independence of these
tails over the common base is what makes distortion unnecessary here.

## Base and the two smallest tail coordinates

For \(e_p\le T=10^6\), enumerate the allowed exponent tuples. There
is only one possible prime for each order, namely \(p=e_p+1\).
Check exact trial primality and joint order by modular powers at each
maximal proper divisor. For the remaining orders use differences
of finite sums and the full geometric sums. For the base the full
reciprocal sum is \(\sum_{a\ge1,b\ge0}2^{-a}3^{-b}=3/2\); for a given
\(q\) it is \(3/[2(q-1)]\), because \(r\ge1\).

Under uniform base measure, the p=5 hit overlaps the p=7 and p=13
hits in masses \(1/24\) and \(1/48\), independently of their offsets.
The replay checks both intersections by enumerating the mod-36
pairs and comparing residue frequencies directly. Insert any missing
or empty one of these three hits as a dummy coset with an arbitrary
offset. Count the p=5 hit first and only count the other two outside
it; subtracting the two overlaps is safe even for triple intersections.
The base upper bound including the geometric remainder is
\(0.605818475966\) (rounded).

For \(q=5,7\), let \(a\) and \(b\) be the fractions of the fibre
covered by the enumerated and remaining groups separately. Their
full union has fraction \(\alpha_q\le\min(1,a+b)\), so
\(\alpha_q^2\le a^2+2b\). Two base cosets of indices \(g,h\) have
intersection measure at most \(1/\operatorname{lcm}(g,h)\): if
nonempty their intersection is a coset of a subgroup whose index
is divisible by both \(g,h\). Applying this to the square of the
known sum, and using the reciprocal bound for \(\mathbb E b\),
gives \(0.135942752428\) at \(q=5\) and \(0.033785627580\) at \(q=7\).

## All remaining coordinates at once

For \(q\ge11\), first note \(24\nmid e_p\) for a full joint order:
if \(p\equiv1\bmod 24\), then both 2 and 3 are squares modulo \(p\)
by quadratic reciprocity. The permitted \((a,b)\) therefore lie in
the union of \(U=\{a\ge1,b=0\}\) and \(V=\{a\in\{1,2\},b\ge1\}\).
For two distinct rows (or two copies of the same row in the moment),
the base intersection has measure at most
\(2^{-\max(a,a')}3^{-\max(b,b')}\). Summing over the full set \(U\cup V\),
the \(U\times U\), \(V\times V\), and two cross contributions are
respectively \(3,5/4,7/4\), giving 6. These follow by summing
\(\sum_{i,j\ge1}q^{-\max(i,j)}=(q+1)/(q-1)^2\).
Summing the two \(q\)-primary exponents independently gives
\(1/(q-1)^2\), so \(\mathbb E\alpha_q^2 \le 6/(q-1)^2\).

The replay sums this bound for primes through 10,000, using upward
integer rounding at scale \(10^{12}\). For the rest, it sums over all
odd integers (not merely primes) by the decreasing-integral
upper bound \(6/[4(5000-1)]\). Therefore all \(q\ge11\)
contribute at most \(0.208964465214\) to the bad-base union.

Since \(\Pr(\alpha_q=1)\le\mathbb E\alpha_q^2\), the union bound over
the base hits and all bad fibres has exact upper bound

~~~
12871905924573376452939229386855889
/13074411281572202083200000000000000
~~~

which is \(0.984511321188<1\). This proves existence of a good base for
every finite pool, independently of its offsets. No estimate assumes
that sufficiently large orders are absent.

## What to try next

When an order contains \(q r\) for distinct \(q,r\ge5\), the fibre
at the later coordinate depends on the earlier one's choice. The
independent-choice step above no longer works. A meaningful next
test is a distortion bound for a class with **two** such coordinates,
using the verified fibre bounds as the baseline and tracking the
cost of the new mixed rows separately. The 1.55% margin here is a
mass of good *base* points, not a proven budget under a different
distorted distribution; a splice has to re-establish the moment
bounds under that distribution.

For a second arithmetic check, a prime-first sieve through 1,000,001
matched all three exponent-first censuses exactly: 14, 39 and 25
qualifying primes for the base, q=5, and q=7, respectively.
