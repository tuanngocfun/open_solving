# W75 H3 algebra review — HOLD

Pinned checkout: `d2f356e74a7061ca528047696392e9efad368655`. Source locations below are relative to the Wave75 archive. This is a scoped independent audit, not a proof of Erdős #203.

## Track 01: P0 incompleteness in the asserted 0/48 result

The delivered `w75_t01_v2zero.py` does not agree with its synthesis or its own docstring:

* At the generic weight-6 consistency step it takes 5-by-5 augmented minors regardless of how many independent columns remain. Whenever `d<6`, the D column of `M6` is identically zero. The fixed 5-column determinant vanishes automatically, and the script prints `IDENTICALLY ZERO aug6 5x5 minors mod fp!` and continues. A live unmodified run reached row 46 and confirmed 24 such rows; captured partial output in t01_partial.log. This alone contradicts the 0/48 synthesis claim. For instance (4,11,10,3) has only B,C independent at weight 6 after eliminating A via reciprocal recurrence, so 3-by-3 augmented minors are the appropriate necessary consistency test. The 0/48 "identically zero" statement does not describe this executable.
* `clear_vec_qq_to_zz([dp_q], M_SYM)[0]` removes the common integer content of a singleton determinant before `res_z_and_cont` is called; a numerator whose coefficients all vanish at a prime can therefore lose that prime. The exact numerator content must be preserved in necessary support calculations. The comment promises separate LC(fp) exceptional-prime handling, but `lc_fp` is merely printed. It never augments the candidate prime set.
* In the finite field check, `rhs6_fq` is the original W65 mixed-term evaluator. It does not restore the A complete-homogeneous recurrence h6(A)=h3(A)^2 for short A and uses all four M6 columns, allowing an unconstrained A moment. Correct active columns remove A and B moments when their sizes are <6, and place the short A/B recurrence on the RHS. C/D are elementary polynomial coefficients, not A/B reciprocal moments, and vanish beyond cardinality. The test also labels `NO_V3` a surviving candidate by its condition `status != "W6_ELIM"`.
* Actual main runs only W65's 48 factors. It does not implement the advertised all-61 M4 simultaneous minors, Sub-branch B diagnostics, or symbolic recurrence derivation. A list of open targets is not a newly certified census.
* The recurrence itself is sound: H(t)=1/E(-t), h1=h2=0 gives elementary e1=e2=0, h3=e3; for 3<=|A|<=5, h4=-e4 and h5=e5 normally. **The asserted unconditional h4=h5=0 needs the applicable branch conditions** (e.g. M4/M5 full rank eliminating their moments); it does not follow merely from h1=h2=0. With h1=h2=0 and e6=0, h6=e3^2 regardless of e4,e5. Concrete finite-field counterexample over F13: distinct A={1,5,8,12} gives elementary vector (e0,e1,e2,e3,e4)=(1,0,0,0,12), hence h1=h2=0 but h4=1. This refutes the unqualified algebraic implication, not a branch that separately forces h4=0.

### Independent scoped repair diagnostics

`check_v2zero_finite.py` rechecks all 10 proper K0=0 roots of the historical 511-root ledger, nullity exactly 1, restoring the A moment and using active M6 columns. It agrees on 5 old/new W6-ELIM and 5 old/new W6-SURV, not a complete local-cover classification. In particular row4 F13 m=2 is eliminated in this v2=0,v3≠0 branch, and row21 F17 m=9 remains weight-6-consistent but later W8 exclusion is a separate result.

`check_v2zero_support.py` rebuilds the first ten W65 factor rows over QQ[m]/(f). The chosen M3 cofactor vector is not primitive-normalized, so primes where it vanishes are retained via vanishing RHS; all determinant numerators retain content. The corrected augmented minor order is #active columns + 1. All ten give nonzero integer GCD obstructions, including originally skipped rows 1–3, whose residual support after removing primes <=19 is 1. LC(f) exceptional primes must be handled separately. `check_repaired_support_roots.py` factors the residual support (SymPy primality checks, not standalone certificates for >64-bit primes), intersects f and K0 and checks proper nondegenerate slopes. Only (row4, q=13, m=2) remains in these first ten necessary support candidates; the independently corrected finite rank check rejects it. This is a usable repair prototype, not a complete all-48 or all-61 support proof. Remaining 38 factors not rerun by this prototype, and all M3 exceptions outside these factors still require the separate all-weight census.

## Track 03: arithmetic replay PASS, scoped

Original script completed with exit 0 under Python -B -O. 144/144 M2 residuals, 768/768 M3 cofactor-vector residuals (including zero vectors), 39/39 selected square M4 system checks, 34/34 counted RHS matches (alpha>=6), 39/39 lcm/gcd identities, seven corrected branches gcd=1, AST 0/0/0. Elapsed 211503 ms. This repairs Wave74's report-vs-executable gap. M4 is explicitly a selected square submatrix, not an all-five-row solution. The lcm/gcd identity by itself says nothing about arithmetic support completeness. The seven corrected v2≠0 cases are separate from the v2=0 branch.

## Track 04: arithmetic replay PASS; boundary and completeness correction

Live original T04 succeeded with 61 shapes, 511 ledger roots, 172 det(M1_CD)=0, 121 proper q>max detections and 0 proper q>max,K0=0 detections among those roots. Exact invertibility for 0<a,b,c,d<q follows from q being prime. The original large-resultant path leaves eight rows >140 bits unfactored (printed in its own log). Thus it does not prove full-slope, all-prime centering invertibility beyond the checked inputs.

Boundary report incorrectly calls its 51 variable incidences 51 distinct pairs, and 35 incidences "Cauchy–Davenport excluded." Deduplicating yields **41 distinct shape/q cases = 16 trivial full diagonals + 25 genuine nonempty CD exclusions**. Eight shapes (a,11,11,a−2), a=4..11, q=11, are incorrectly counted both trivial c=q and excluded b=q (the last also a=q). For c=q complement U is empty and Cauchy–Davenport requires both input sets nonempty; the asserted sumset lower bound is not valid. Since a full diagonal covers the grid, these are genuinely trivial covers, not exclusions. `check_boundary.py` verifies the partition directly. For proper q>max this does not change the elementary invertibility fact; it does prohibit an unconditional boundary exclusion claim.

## Reproduction

Original t04 / t03 logs retained. Original t01 live output was obtained with `ERDOS_REPO_DIR=REPO python -B -O -u w75_t01_v2zero.py`; t01_partial.log is a partial snapshot through row 46; no claim that the CLI finished. The independent checks use the pinned Wave65 generator and Wave73 root ledger.

```sh
BASE=REPO/erdos-203/astra63-frontier/waves48-63-audit-notes
GEN="$BASE/wave65/review/derived-h3/certify_beta11_h3_all_minors.py"
LEDGER="$BASE/wave73/source/01_h3_full_48_support_ledger/h3_support_all48.jsonl"
T01=SOURCE/01_h3_all61_v2zero_and_algebra/w75_t01_v2zero.py
python -B -O check_boundary.py
python -B -O check_v2zero_finite.py "$BASE"
ERDOS_REPO_DIR=REPO python -B -O check_v2zero_support.py "$GEN" "$T01" 10
ERDOS_REPO_DIR=REPO python -B -O check_repaired_support_roots.py "$GEN" "$T01" "$LEDGER" check_v2zero_support.log
ERDOS_REPO_DIR=REPO python -B -O SOURCE/01_h3_all61_v2zero_and_algebra/w75_t04_centering_necessity.py
python -B -O SOURCE/01_h3_all61_v2zero_and_algebra/w75_t03_symbolic_and_reciprocal.py "$GEN" "$LEDGER"
```

**Recommendation:** retain historical artifacts on draft PR, do not merge or close Issue #4 until active-column, complete support, characteristic and centering exceptions, and global lift obligations are addressed.
