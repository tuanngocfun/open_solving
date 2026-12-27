# Wave 65 H3 reproducibility repairs (independent)

**Scope: local finite-field coefficient obstructions only. Erdős #203 remains open. Issue #4 remains open.**

## Source and packaging corrections

The supplied Wave 65 archive's `01_h3_full_48_all_minors` contains the all-minors checker but not `certify_beta11_h3_repaired_48.py` or its optional `gmp_ecm` executable. The mutation test imports the former name and checks its AST by path. It therefore cannot pass standalone. The source-copy changes in this directory fix both name references. The reported 13-case extra adversarial suite is not included in the supplied archive; do not claim independent rerun of those 13 cases.

The original checker silently accepts malformed selections/unknown options in some modes and ignores `--out-tsv`. The derived checker adds exclusive `--all`, `--range`, `--indices` selectors; rejects empty, out-of-range and duplicate indices; accepts `--out-tsv`; and distinguishes `UNFAC_REMAINING`, `FACTOR_COMPLETE_LIVE`, and `FACTOR_COMPLETE_NO_REPORTED_LIVE`. These labels communicate factor accounting, not complete elimination. Its default output name differs from the historical TSV; the supplied source and log remain untouched.

## Missing Row 32 factor proof and replay

An **unmodified standalone** `python3 -B -O certify_beta11_h3_all_minors.py --range 1 48` run returned 48 factors, unfac=1, tested=508, live=216, rather than the provided 0/511/218. The only unresolved item was Row 32, tuple (9,11,10,8), degree 24, M1 rank-exception cofactor

```
316381867157812957904202121124682158428066468633
= 179675444598409 * 1760852006599762566813775639147537
```

Both factors passed the existing SymPy primality predicate; the independent council additionally proved the larger factor by Pocklington. Correct explicit `--indices 32 --out-tsv row32_review.tsv`, with the old W64 `gmp_ecm.c` compiled locally, reproduced the supplied exact statistics unfac=0/tested=10/live=7. The exact pair is now pinned in the derived checker, so its own validation checks the multiplication and primality predicate without calling ECM. `row32_pinned.log` and `.tsv` confirm 0/10/7 again. The original 77-digit Row 8 cofactor remains excluded by all augmented W6 minors; Row 32 is a distinct rank exception. The known factor pair resolves missing runtime dependency for this row. Do not imply that SymPy's primality predicate alone is a rigorous certificate for every other prime larger than 64 bits. Separate proof certificates are required where that distinction matters.

## Ten scoped local cases: both v2 branches

The unchanged `w64_w6_survivor_replay.py` enumerates every nonzero raw v2 over F_q, using only active coefficient slots and exact four-factor convolution. All ten reported cases eliminated at weights 6 (1), 8 (7), and 12 (2). The new `w65_v2_zero_replay.py` starts with v2=0, enumerates all active coefficient choices through the maximal directional degree 11, and in each case retains one state with every positive-weight coefficient zero. For w=3,4,5, the state counts are q; from w=6 through w=11, counts are one. The zero-positive-weight state means the normalized monic polynomials are monomials, not configurations with distinct offsets of multiplicity greater than one.

The new replay checks first-order normalization preconditions. For the ten cases, alpha and beta are units modulo q (alpha<=11, beta=11, q>=13), and the M1(c,d) determinants in case order are 7,14,13,16,7,5,7,4,9,10, all nonzero modulo the associated q. **Conditional application to a geometric model:** if the original system is represented by monic offset-polynomials A(X), B(Y), C(X+Y), D(X+mY), with their positive-degree coefficient vectors constrained by the stated weight equations and those constraints arising from a translation-invariant cover property, then translating X and Y can set the first coefficients of A and B to zero (the coefficient change is degree times translation). The first weight equations then force the first coefficients of C and D to vanish because M1(c,d) is invertible. Under this established normalization and a distinct-offset requirement, the surviving all-monomial state is inadmissible since alpha,beta>1. Thus there are no nontrivial normalized coefficient solutions in these ten cases. This is not a theorem for every exceptional prime or an assertion about every h1 branch without the geometric-to-polynomial and translation argument. It says nothing about the other reported LIVE cases or the global Erdős question.

## Replay

```
python3 -B -O test_h3_cli.py             # 5 test groups, incl 12 invalid CLI subcases
python3 -B -O test_h3_mutation_regressions.py  # 4/4
python3 -B -O w64_w6_survivor_replay.py   # 10/10 nonzero-v2 cases
python3 -B -O w65_v2_zero_replay.py       # 10/10 unique monomial states, M1 unit checks
python3 -B -O - <<'PY'
import certify_beta11_h3_all_minors as rep,sys
rep.GMP_ECM_BIN='/nonexistent/disabled-for-pinned-replay'
sys.argv=['certify_beta11_h3_all_minors.py','--all','--out-tsv','h3_full_pinned.tsv']
rep.main()
PY
```

The full pinned rerun finished with the ECM helper explicitly disabled: 48/48 factors, unfac=0, tested=511, live=218, 10 scoped W6 reports; all first 15 TSV fields match the supplied 48 rows. Every new row has `FACTOR_COMPLETE_LIVE`; this is intentional and not equivalent to elimination. See `h3_full_pinned.log`, `h3_full_pinned.tsv`, and `h3_derived_tests.log`.

Do not track the compiled `gmp_ecm` executable; it was a transient diagnostic, not needed by the pinned deterministic factor pair. The historical C source is useful provenance but is not required for this rerun. Further work: audit all other LIVE statuses, rigorously certify large-prime assumptions, and integrate machine-checkable generic matrix induction if desired. Do not mark Issue #4 resolved merely because no unfactored supports remain.
