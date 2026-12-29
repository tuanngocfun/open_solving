# Council cross-review of W79 H3 centering ODE

Verdict: ACCEPT the general balanced-shape centering identity, subject to the stated proper-prime and nondegenerate-slope hypotheses. This is independent algebraic checking, not an inference from the numerical test counts.

Let K(m) be the coefficient of Y^(b−1) in (1+Y)^c(1+mY)^d, for positive cardinalities with c+d=a+b−2 and q>max(a,b,c,d). Write k_j = binom(c,b−1−j) binom(d,j). The exact consecutive-coefficient identity is:

```
(j+1)(c−b+j+2) k_(j+1) = (d−j)(b−1−j) k_j.
```

It follows from the factorial binomial identities (including zero endpoint coefficients). Thus the coefficient of m^j in the proposed differential equation vanishes:

```
m(1−m)K'' + [c−b+2+(d+b−2)m]K' − d(b−1)K = 0.
```

Since there exists at least one legal binomial index, K is nonzero in F_q[m], with degree at most d<q. At a root m₀ outside {0,1} of multiplicity 2≤r<q, the leading coefficient of the first ODE term at order r−2 is m₀(1−m₀)r(r−1) times the nonzero leading coefficient of K. The other terms vanish to higher order, contradiction. Hence K'(m₀)≠0.

For u,v the consecutive coefficients of the polynomial with exponent c−1, and s,t with exponent d−1, one has K=u+v=t+ms, K'=ds, and (b−1)K=cu+dms. Then

```
det M_(1,CD) = ut−sv = (u−s)K+(1−m)us.
```

At K=0, substitute u=−dms/c to obtain cd det M_(1,CD)=m(m−1)(K')²≠0. The two input means can be removed by translations because a,b are nonzero in the field. With input first coefficients zero, weight-one remainder equations then force both output first coefficients zero because the matrix is invertible.

This proves centering for balanced distinct-root local covers over proper prime fields at legal slopes (assuming the two weight-one coefficient rows exist; they do for the canonical a,b≥2 model). It does not extend automatically to q equal to a cardinality, slope 0 or 1, unbalanced cardinalities, or global arithmetic realizability. In particular, centering is an allowed normalization, not the assertion that an arbitrary untranslated cover already has zero mean. No global bridge B1–B5 is closed by this theorem.

An independent integer-only check of 181,447 coefficient recurrences for a,b=2..24 and all balanced positive c,d passed (check_centering_recurrence.py, centering-check.log).
