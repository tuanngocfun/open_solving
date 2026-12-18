# A sixth anchor for pure and noncube covers

With the same unrestricted finite-cover models and sparse tail as the
[five-anchor certificate](../mod144/README.md), adding \(p=37\) on the mod-144 base
shows that either kind of finite cover needs at least **1,732 distinct
fixed primes**. This places no cap on subgroup indices or orders.
At budget 1,731 the 576-case replay has maximum
\(999972452806232896/10^{18}<1\), with old orbit \((0,0,0,0,0)\),
new target \(2\bmod12\), and split \((23,62,1646)\).
At budget 1,732 this same majorant reaches
\(1000078349806232896/10^{18}>1\); this is a limitation of the
particular reference law, not evidence of a cover.
This experiment does not change the cube certificate.

## Local change to the reference law

Keep each mass from the five-anchor noncube distribution on each coset of
\(K=\langle(12,24)\rangle\). The form \(k+26\ell\bmod36\) is primitive for
\(p=37\). Its image on \(K\) is \(12\mathbb Z/36\mathbb Z\), with kernel
\(K_0=\langle(36,72)\rangle\) of size four. The 48 original classes and
the 12 targets modulo 12 for the new form therefore give exactly 576
normalized cases.

The three \(K_0\)-cosets in an old \(K\)-coset have distinct values of
the new character. Delete the one at the actual normalized target if
present, and divide the old coset's mass equally over its remaining
two or three cells. A dummy target can be used if the prime is absent.
This preserves the original \(K\)-coset probabilities and keeps every
other base anchor (including the one that absorbs the fourth-power
cell) excluded. No odd-coordinate kernel or tail coefficient changes.

For a primitive mod-\(g\) profile with coefficients \((a,b)\),
replace \(h=\gcd(g,12(a+2b))\) by \(h_0=\gcd(g,36(a+2b))\).
A compatible new cell has the same equal-fibre formula, with \(h_0/e_p\)
in place of \(h/e_p\). Recompute, rather than inherit, all known row caps
and unseen offset maxima. Recompute every budget split using the
same upward rounding and exact monotone split search. The caps only
concern this choice of measure and the same sparse tail; no optimization
claim over all six-anchor measures is made.

## Replay

From this directory, with Python 3.10+ and NumPy:

~~~sh
python3 -B check_sixth_anchor.py > /tmp/check_sixth_anchor.log
diff -u sixth_anchor.log /tmp/check_sixth_anchor.log
~~~

The six-anchor certificate is a partial finite-cover result, not a
solution of Erdős #203.
