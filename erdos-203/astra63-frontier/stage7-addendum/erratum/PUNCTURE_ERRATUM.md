# Stage-7 erratum: parallel pairs at the fifth-power puncture

The **Stage-7 theorem is unchanged**: any pure cover, or any noncube
hybrid cover in the paper's model, using only primes of index at most two
must use prime 73, prime 97, or an even-order index-two prime whose joint
order has a prime factor at least 11. This note corrects one step of the
hybrid proof and gives a slightly larger certified numerical bound. It
does not edit the original submission or exclude the full index-two family.

## What changes

Section 5 of the [Stage-7 addendum at the preserved baseline](https://github.com/tuanngocfun/open_solving/blob/82c8e6d021d602a9ad208702e443758c08bae241/erdos-203/astra63-frontier/stage7-addendum/Erdos203_Stage7_Addendum.md)
incorrectly treats the projection of every two-equation reduced
5-primary affine intersection as the origin modulo 5. Saturation only
forces each *original row* through the origin modulo 5. If the two original
rows are parallel modulo 5 and the refinement fixes the free variable
modulo 5, the affine intersection can project to a **nonorigin** singleton
on their common line.

For example, take full-order primes 701 and 10501, of orders 700 and
10500. Their 5-primary forms are \(k+4\ell\pmod{25}\) and
\(k+89\ell\pmod{125}\). Take \(m=t^5\) where \(t=3589273831\).
Then \(t\equiv1\pmod6\), \(t\equiv11\pmod{121}\) (so \(m\) is not a
cube), and \(-m^{-1}\equiv 6\) modulo each prime. The pair of congruences
is \(k+4\ell\equiv 5\pmod{25}\),
\(k+89\ell\equiv90\pmod{125}\), as both hit at \((k,\ell)=(1,1)\).
Eliminating \(k\) gives \(10(\ell-1)\equiv0\pmod{25}\), forcing their
intersection to project to \((1,1)\pmod5\). Its uniform density is
\(1/625\), and its density after removal of the origin modulo 5 is
\(1/600=(25/24)/625\). Both primes have largest order factor 7 and lie
in the actual finite stage-7 census.

## Exact repair and simultaneous punctures

In the archived `q7_whole_finite.py` notation, `V` is the relaxed
predecessor description at 5 and `X` the exact refinement. In the
**no anchor-enumeration** variant, leave the relaxed candidate `a`
unchanged and multiply the refined candidate `b` by \(25/24\)
when `len(X) == 2 and len(V) == 1`. Only then take the pointwise
minimum. This condition identifies exactly the parallel-refined case.
Apply the factor only where a fifth-power puncture is possible; using the
repaired cap for all noncube hybrids is conservative.

The other cases are unchanged. When the two original forms are transverse
modulo 5, their affine intersection projects to the removed origin.
A single retained row has no greater density after the puncture:
its reduction is a line through the origin. Its intersection with the
trigger line has zero punctured mass in the transverse case, and no more
than the single-row mass in the parallel case. If no row constrains 5,
the trigger has punctured mass \(1/6\) before distortion, so the original
\(1/4\) bound after distortion is still valid.

For a parallel-refined intersection, both its density and the density of
its intersection with the trigger increase by **at most** \(25/24\) under
uniform origin puncturing. With the stage-5 cap \(5/4\), they are both
bounded by \(25/24\) times the old single-pair majorant. The old trigger
cap in this case is \(c=1\). On the stage-7 fibres the envelope remains
\(h+(g-h)\mathbf{1}_{E_5}\): puncturing at 7 on untriggered fibres is
handled by the original depth-one deficit, and puncturing at 7 on
triggered fibres does not change the reference law because the erased
line of 71 contains the origin. Thus the same envelope holds even if
both odd coordinates are punctured. Integrating it against the repaired
5-primary estimate is valid since \(h\ge0\) and \(g-h\ge0\).
The reference deletion, the later-stage conditional caps, and the old
geometric tail bound do not change.

The replay compares the exact old and repaired finite caps over all
\(74^2\) ordered pairs. Fifty ordered pairs change, increasing the
finite cap by \(154429369/144816340354560\). The repaired total for
noncube hybrids is
\[
\frac{16735725919890945145994023437643}
     {16764301600294752000000000000000}
= 0.9982954446\ldots < 1.
\]
The original \(0.9982943782\ldots\) calculation for pure covers does
not use a fifth-power puncture and is unchanged. This correction does
not establish the old numerical cap for all noncube hybrids.

## Replay

Keep the archived replay unchanged and run the new stdlib-only checker
against it. The two Python inputs are pinned by SHA-256 inside the
checker. The checked-in log is the expected output.

~~~sh
python3 -B -S check_puncture_erratum.py PATH/TO/stage7-addendum/replay
~~~
