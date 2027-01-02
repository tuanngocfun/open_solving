# Wave66 independent symbolic and matrix audit

## Verdict

**PASS for the normalized generic rational-function census; HOLD for Issue #4.** None of these runs certifies arbitrary finite-field specializations, including the bad-prime boundaries discovered by the independent H3 reviewer.

### Reproduction

- `shipped_beta21_exact.log`: fresh `python3 -B -O verify_symbolic_Zm_beta21.py`. All mathematical output matches the supplied log; only elapsed time differs.
- `shipped_beta21_modular.log`: fresh `python3 -B -O verify_beta21_independent.py --check-zero-rank`. Entire output matches the supplied log byte-for-byte.
- `shipped_step4.log`: fresh `python3 -B -O verify_all_k_step4_k2_to_6.py`. Mathematical output matches; elapsed time differs.
- `python3 -B -O verify_beta21_guarded.py --beta-min 21 --beta-max 21 --check-zero-rank`: adds the missing explicit CLI bound for 21 and expected histogram/rank-check guards. Exit 1 for invalid range 21..22. The original default invocation does process 21 but explicit 21..21 was erroneously rejected.
- `python3 -B -O check_step4_exact.py`: independent exact SymPy Q(m) recurrence for two balanced families; tests all unreduced coefficient equations, actual Laurent order and leading coefficient, pole numerator and simple denominator zero. It imports no shipped checker. All 10 cases passed; see `check_step4_exact.log`.

### Beta21 scope

The two modular witnesses are exact at (p,m)=(1000000007,1234567) and (1000000009,2345678). Each newly enumerates 271 canonical tuples, histogram 263 W4, 2 W6, 2 W8, 2 W10, 2 W12. Prior range 3..20 has 1584, histogram 1528/26/18/10/2. Total 1855 distinct canonical shapes.

The new run checks 6118+6118+25827=38063 full-active-column-rank matrices. Historical cumulative 43253 includes both W65 witnesses at beta20 and both W66 witnesses at beta21; it counts witnesses, not 43253 distinct matrices. W65 had 31017; W66 adds 12236 new beta21 checks.

Each nonzero modular determinant witnesses a nonzero determinant polynomial in Q(m). Prior active systems have full rank at the chosen point, so each unique generic solution, if it existed, could be specialized there through an invertible minor. At the terminal weight, an augmented rank larger than the number of active columns contradicts that generic solution. The normalization chooses a nonzero coordinate in the 1D v2 kernel; higher even coefficients scale by powers of this coordinate, odd coefficients are zero by homogeneous full-rank equations. The same rank checks establish that conditional on h1=v2=0, no lowest nonzero active coefficient exists. This is not an argument that arbitrary specializations retain those ranks.

**A/B reciprocal recurrence is essential.** Above the number n of roots, complete homogeneous coefficients of A or B do not vanish in general; they obey the generating-series reciprocal whose coefficient polynomial has degree n. The independent modular checker computes that recurrence for every inactive A/B slot. The original W4 specialized checker uses h4=h2² when a=3 (and analogous b=3). All eight higher-weight beta21 candidates have a=3, and original even routine explicitly sets h_(2r)=h2^r. This is valid given h1=h3=0 because the reciprocal cubic reduces to 1-h2*t². Odd full rank and h3=0 are independently checked by the modular verifier. The separate H3 finite-field truncation bug therefore does not invalidate the generic beta21 witness.

### Step-4 discrepancy

The supplied new script tests (3,4k+1,2k+1,2k+1), not the earlier all-k family (3,4k-1,2k,2k). It sets A/B active through every weight so it does not impose the above-cardinality A recurrence; an inconsistent relaxed system can be useful as an obstruction, but cannot itself verify the intended recurrence or its normalized valuations. Its `pole_expected` is merely assigned and printed, never compared to an actual numerator. It calculates `lc_eps` of a nonzero minor at m=1+eps but never checks the claimed normalized leading coefficient, which refers instead to m=1/eps. It does not prove the claimed unreduced valuation induction.

The independent checker verifies both balanced families for k=2..6, imposing the reciprocal A/B recurrence and every original coefficient row. For c=d=n, L=C(n+1,4), the genuine base Cramer numerator at m=1 is 6*C(c+d+1,4) (Vandermonde), and the determinant has a simple zero. The displayed Wave66 values 6*C(4k+1,4) are for the even family, not the odd family tested there. The actual odd-family values are 1980, 8190, 23256, 53130, 105300. The checked terminal 2x2 minor divided by m^(2d) has leading coefficient -2*L^(k+1)/k! at infinity, degree k. The k=6 even value is -19106110637115734375/72; the k=6 odd value is -1007021035035021007001/360. All intermediate B,C,D valuation checks passed.

This is stronger finite evidence but is **not** a machine-checked induction for arbitrary k. Neither normalized generic result nor the finite exact check closes Issue #4 or Erdős #203.

### Additional normalization preconditions

`python3 -B -O verify_h1_preconditions.py` independently checks all 1855 canonical shapes at each exact witness. Every pair of C,D columns in M1 has nonzero 2x2 determinant; a,b are units at both witnesses and are nonzero in Q(m). Thus the C,D minor is nonzero generically. Conditional on the original geometric coefficient model being invariant under translating X,Y, and with complete homogeneous h1 equal to the sum of the roots, one can choose translations to force h1,A=h1,B=0 (their changes are a and b times the translation). Then the weight-1 equations force h1,C=h1,D=0 by nonsingularity. This addresses the generic rank preconditions only, not a finite-field statement for characteristics dividing cardinalities or exceptional slopes; the normalization issue in H3 remains.
