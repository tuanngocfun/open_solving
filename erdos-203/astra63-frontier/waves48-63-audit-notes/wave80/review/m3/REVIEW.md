# T03 independent review: centered v2=0, v3≠0

**Verdict: conditional pass of scoped mathematical census after reciprocal correction and deterministic factor evidence.** No global Erdős #203 closure or issue-close recommendation.

## Actual reproduction

At input repo HEAD `44bd926ac607c66503de672eedaa36e86324b3a2`, ran:

```sh
ERDOS_REPO_DIR=<pinned_checkout> python3 -B -O <wave80_source>/w80_t03_all61_v2zero_v3nonzero_closure.py
ERDOS_REPO_DIR=<pinned_checkout> python3 -B -O reciprocal_recheck.py
ERDOS_REPO_DIR=<pinned_checkout> python3 -B -O factor_audit.py
python3 -B -O certify_factor_products.py
```

Original live T03 exit 0, elapsed source-reported 14,304 ms. 61 shapes; 67 irreducible factors excluding 0/1; 5 generic rank drops; 57 nonunit proper residuals; 102 nongeneric and 10 generic a=3 finite roots. Outcomes on 102 nongeneric roots: 93 W6 inconsistent, 4 W8/W9 inconsistent, 1 nonsquarefree A, 4 complement-C e2 nonzero. No survivors. The ten a=3 roots also eliminate. Full original output: `live_t03.json`.

## Reciprocal correction

A and B use reciprocal polynomial coefficients, C and D direct coefficients. Write H(t)E(t)=1 for reciprocal A. If h1=h2=0, then for a<6, e6=0 gives h6=h3², not only for a=3. If h5=0 and a<8, e8=0 gives h8=h4²; this must enter the W8 inconsistency test. Once h4=h5=0 and a<9, e9=0 gives h9=2h3h6−h3³, not just h3³ for a=3. B has size 11 so no corresponding tail at weights ≤9; C/D are direct coefficients. These terms were missing in the original finite-root routine (except the a=3 case). The corrected routine also records every finite root outcome. Corrected replay with those three amendments retained identical counts and zero survivors; this is a real source logic gap but **no false elimination was observed** in this census after correction. Recommend integrating amendments into source checker rather than retaining a silent special case.

Complement proof: a centered set C of size q−2 has missing distinct x,−x in Fq, with x≠0, sum of squares −2x²≠0. Thus e2(C)≠0 for q>3. Squarefreeness checks use the forced zero coefficients to show a factor x² or x³ of a set polynomial; such multiplicity is forbidden. Rank-three M3 implies at most a one-dimensional normalized kernel; normalize nonzero v3 by homogeneous scaling and use W6, W8, W9 consistently. The generic m=−1 case uses 11-smooth gcds of rank and augmented-system minors, so proper q>11 cannot divide all such minors. The a=3 generic case uses resultants over K0 and the special normalized solution; checked denominators have only excluded small prime support.

## Deterministic residual primality

Source `factor_certified` uses SymPy isprime, whose >64-bit branch is a probable-prime test, not a standalone mathematical certificate. Wrapped the actual factor discovery, multiplied every factor with multiplicity back to its residual (57 distinct residuals), then verified 92 distinct primes independently: 88 using deterministic seven-base Miller–Rabin for n<2^64, 4 using recursively verified full n−1 Pocklington certificates (all n−1 factorizations multiplied back, Fermat and gcd witnesses checked). All PASS. See `factor_products.json`, `factor_certificates.json`, and scripts above. These new prime certificates are for T03 residuals; the W79/T09 inventory alone is not a substitute. The separate generic a=3 root list uses only the observed small explicit primes.

## Scope and governance

All evidence applies only to the stated 61 canonical beta=11 shapes, proper primes q>max(a,b,c,d), legal slopes, centered v1=0 and branch v2=0/v3≠0. It does not resolve v2≠0, arbitrary global lift, all beta, composite moduli, or the original open problem. Keep PR #2 HOLD and issues #3/#4 open pending other tracks and provenance. 
