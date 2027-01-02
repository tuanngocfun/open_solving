# Independent Wave 72 rounding reconciliation

**PASS with one corrected odd floor; HOLD global scope.** I did not reuse the aggregate implementation. A separate exact-integer Python pass of the fresh 75,249-hit stream groups each charge by its denominator $d=e/q^2$, so each group contributes $n_d/d$. For each grouped term, floor and ceiling on a $10^{27}$ grid bound its value outward. Summing and checking both endpoints on the $10^9$ grid certifies the following table without floating point. K1 is separately computed as an exact Fraction summing inverse minimum denominators over all $2q$ slopes; the six resulting fractions match the supplied JSON exactly.

| q | All hits | Odd hits | K1 ceil | All-hit ceil | Odd floor | Odd ceil | K1 dual gap floor | All-hit dual gap lower floor |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|5|48510|6253|194369827|686850217|91828776|91828777|951407543|828287445|
|7|17536|2289|219284885|509151698|49005845|49005846|963452519|915141383|
|11|4407|535|89175565|216952986|49101967|49101968|991082443|978304701|
|13|2682|386|557627879|691874489|46437743|46437744|953531010|942343792|
|17|1263|162|182903895|244140091|105530972|105530973|988568506|984741244|
|19|851|108|71300103|127401032|14401943|14401944|996038883|992922164|

All rounded fields above are units of $10^{-9}$. The q=5 odd-floor field in the original JSON is 91828777, which is actually the valid upper ceiling, not a valid lower floor. The other five odd floors agree. For an upper bound use the **odd ceiling**, never a lower floor. The all-hit upper bound remains strictly below 1 for every q. No mathematical coverage conclusion changes from this rounding correction.

The dual gap formula is $1-B/(q-1)$ with $B$ the actual family budget. Original dual floors are valid for the **K1** choice only; the all-hit column instead uses the conservative upper bracket for K-infinity. The escape-set coordinates should be $U=u$ and $W=u+v$ if defined by the two original normals; merely saying raw $u,v$ are nonzero misidentifies the two excluded lines. Any affine nonzero normal has at most $q-1$ points on a nonzero-coordinate square, so the upper bound still holds for those coordinates as explained in the geometry audit. Neither budget accounts for other slopes, outside-cutoff primes or shallower depths.

Reproduce from the Wave72 directory after regenerating the independent hits stream with the census instructions:
```sh
python3 -B -O review/check_rounding_independent.py /tmp/w72-independent-hits.tsv source/01_weighted_fiber_and_dual/w72_exact_fiber_summary.json
```
See `rounding_independent.log`.
