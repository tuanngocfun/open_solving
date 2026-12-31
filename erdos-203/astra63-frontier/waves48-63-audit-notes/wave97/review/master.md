# Wave 97 stock master replay

**Scoped PASS** for unoptimized, optimized, and live manifest runs. This is an independent clean replay of the unmodified 12-file incoming ZIP; no source changes were made.

## Runtime and commands

- CPython 3.12.16; GCC/G++ 14.2.0; gmpy2/OR-Tools available through an isolated dependency target. All runs used the same exact clean package copy (OR-Tools 9.15.6755, gmpy2 2.3.2/GMP 6.3.0).
- Execute from a clean directory containing only the 12 supplied files, with dependencies made available in a virtual environment or PYTHONPATH:
  - `python -B -W error::SyntaxWarning test_w97_master_regression.py --selftest`
  - `python -BO -W error::SyntaxWarning test_w97_master_regression.py --selftest`
  - `python -BO -W error::SyntaxWarning test_w97_master_regression.py --verify-live-manifest PATH_TO_W92_REVIEW_FIXTURES`
- Actual live fixture path relative to review repository: `erdos-203/astra63-frontier/waves48-63-audit-notes/wave92/review`.

## Terminal evidence

- `master_B.json`: exit 0, 9/9 child PASS, 19/19 checks true, no errors, AST counts 0/0/0; `cpp_ran: true`, both L12 and L36 matched. G++ was actually available, compilation/execution completed in the master, not skipped.
- `master_BO.json`: exit 0, 9/9 child PASS, 19/19 checks true, no errors, AST counts 0/0/0, optimize=1 forwarded, actual C++ agreement for L12/L36.
- `master_live.json`: exit 0, optimize=1, all 15 roles bound, exactly 61 largest-prime entries, 4 batch names 1A/1B/1C/tail, and correct governance metadata 160+397=557, 53+344=397. Direct fixture-byte verification only, not independent replay of historical evidence.
- Unmodified copy's SHA-256 inventory exactly matched incoming source. No pycache appeared in copied source.

## Scope and omissions

1. The master selftest actually executes the nine child entrypoints, but the M2 CEGAR selftest only checks two steps per period using six seed points (not the reported 120-second live experiments). The master dual checker tests L12 and L36 proofs only. The master neither certifies a new 55440/65520 UNSAT proof nor runs Batch1B.
2. On a machine without g++, the master returns a successful cross-check status while `cpp_ran=false`. That is a conditional skip, not independent C++ agreement; report and require compiler evidence for any dual-verifier claim. No issue for this run: `cpp_ran=true`.
3. Child result wrappers enforce true checks when a checks dictionary is returned; the master output should explicitly distinguish test-level completeness from the child status. It is not alone a mathematical release certificate, and the manifest pins existing fixture bytes only.
4. The playbook describes broader scope than this specific stock cross-check: the actual run proves Python/C++ receipt equality on L12/L36, not all other periods. M1 arithmetic stock selftest uses two exact Python routes; native C++ arithmetic independence must come from a separate run.

**HOLD overall**: these are limited verification-infrastructure and fixed-instance results. No basis for merge, close issues, frontier count increase, or promoting a CEGAR budget-limited run into UNSAT proof.
