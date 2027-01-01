# Council replay assessment — Wave 105

**Vote: RELEASE independently certified finite/conditional results; HOLD stock master as a production release gate, PR #2 and Issues #3/#4.** This report records an interim snapshot of both root master processes, not a claim they eventually passed or failed. Final root receipts supersede this snapshot.

## Actual run progress

Both root master temporary directories contained the compiled native engines plus valid JSON receipts for Tracks 1a, 2, 3. Track 2's embedded flags establish the correspondence: gcds7tki is -B (optimize=0) and vucbrdv1 is -BO (optimize=1). Both master log files were empty; no complete master JSON or Track 4 receipt was present at this observation. The master buffers its report until after all steps, so an empty log is not evidence of a failure, and partial outputs do not prove final master success.

- Both actual Track 1a reports: `status=PASS`, 32/32 certificates, exact pinned SHA `4f8dbf657b98bb40a7f39f444e224fc0f58fdc7fda0b9435b294c4b4bd326ea4`, 4,962 prime-factor entries, 5,102 sum of valuations, native parity true, both native exits zero. These are not counts of distinct primes.
- Both actual Track 2 receipts: 16/16 witnesses; four unrestricted-heavy-support conditional K maxima 46/74/62/74, adjacent bounds 1996/2001, 1999/2003, 1998/2003, 1996/2000. Independently verified all-center arithmetic in cutoff specialist report; stock verifier alone does not establish exhaustiveness or an independent K ceiling.
- Both actual Track 3 reports: PASS scoped local census; no global proof claim.
- Root's separately completed provenance replay in both flags: 42/42 manifest entries, zero syntax warnings, ten checkpoint declarations and nine independently checked ancestor edges. Does not repair historical missing original evidence.
- Root's separately completed synthetic contract replay in both flags: 10/10 mutations and ten unique codes. Not an execution of all actual production entrypoints.

## What 29 steps mean

| Steps | Count | Actual coverage versus release interpretation |
|---|---:|---|
| Compile W103 native GCD and fan | 2 | Real compile (without explicit -Wall/-Wextra/-Werror here) |
| Track 1 dual | 1 | Real native-parity replay of specified 32 unchanged finite certificates |
| Track 1 receipt fixtures | 12 | Fixed CLI cases, judged solely on return code |
| Track 2 | 1 | Witness replay, not independent full center regeneration |
| Track 3 | 1 | Real finite local census, not proof for reduced H3 |
| Track 4 | 1 | Conditional r=1 and fixed-slope local search; stock success predicate omits several reported assertions |
| Track 5 | 1 | Actual 48-row run against support file; certificate chain not authenticated by stock |
| Track 5 selector negatives | 4 | Fixed expected exit 1, not exact structured code in master |
| Track 6 compile + wrapper | 2 | Native compile/real numerical output; stock wrapper may return PASS for mismatched reference |
| Track 7 | 1 | Real projection, stock exit 0 even when reference reproduction false |
| Track 8 | 1 | **Static text check only. Actual Lean kernel compile fails.** |
| Track 9 | 1 | Internal manifest/schema hygiene, not historical completeness |
| Track 10 | 1 | Synthetic contract mutation runner |
| **Total** | **29** | **28 child-process calls plus one static check; not 29 proofs** |

Master `run_step` decides only whether the child return code equals expected. A negative fixture returning 1 from an unrelated exception may satisfy the master. A child emitting an invalid domain outcome but exit 0 may satisfy the master. The report stores only trailing stdout/stderr and deletes child JSON receipts upon temporary-directory teardown. Both positive and negative verdicts should bind expected schema, exact error code, quantities and scope. Also timeout raises an exception before the final report; persist each completed step and report explicit timeout/incomplete status.

A true kernel gate is a separate acceptance requirement: stock Lean 4.19.0 fails line 979; isolated one-tactic repair passes and all 63 theorem axiom checks complete (see `lean/REPORT.md` and `council_lean.md`). Master Track 8 checks file existence and presence/absence of a few strings only; it does not compile, verify axioms or even comprehensively scan forbidden tokens. A successful 29/29 statistic is consistent with this actual kernel failure.

## Release boundary

Independent specialist computations support the exact W102 finite certificates, conditional cutoff thresholds, finite reciprocal/H3 computations, true 5M census, M<=300 census, and repaired formal proof within their stated premises. They do not establish independent unrestricted K, pure-to-hybrid transfer, universal H3 realization, historical 748 provenance, or general Erdős #203. Keep the verified finite scope separate from production gate defects and historical issues.
