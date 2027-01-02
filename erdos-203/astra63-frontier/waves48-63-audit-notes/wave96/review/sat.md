# W96 independent SAT/RUP mathematical audit

**PASS (restricted mathematical method); HOLD for general proof or new frontier claims.** Input file `w96_sat_rup_cert_verifier.py` in W96 package. Both published selftests `python -B ... --selftest` and `python -BO ... --selftest` passed 6/6. Independent `sat_oracle.py` executed under `python -BO`, using reconstructed arithmetic, complete truth tables and an independent unit-closure inference implementation (not the submitted hint order).

- `G = gcd(2^12-1,3^12-1) = 455 = 5*7*13`, exact complete prime pool for this fixed L=12 model. Required residues of m for the four points (0,0),(0,1),(0,2),(1,8) are respectively p=5: 4,3,1,2; p=7: 6,2,3,5; p=13: 12,4,10,5. Each row has distinct residues: each prime covers at most one of four points. Thus three primes cannot cover all four.
- Independently enumerated all 455 residue classes of m, including zero and nonunits. Histogram by covered point count 0..4: [27,212,192,24,0]. The four claimed deleting-point witnesses m=226,376,142,51 each cover exactly the three other points.
- Reconstructed all 22 ordered clauses: 4 positive point-cover clauses and 18 pairwise at-most-one constraints. Exact equality with submitted instance; enumerated 4,096 Boolean assignments, 0 satisfying; deleting each coverage clause in turn yields 6 satisfying assignments. This is independent proof of inclusion-minimal point set.
- All 10 additions including final empty clause also passed independent full-database iterative unit closure. Hence the certificate is sound for this concrete CNF. The implementation's hinted unit propagation is sound as a restricted RUP checker: if propagation from negated candidate reaches contradiction, current active database entails candidate; deletions enlarge allowed models and cannot create spurious unsatisfiability. It is not a general LRAT/RAT checker; keep scope as RUP-only.
- For certificate usage beyond this toy instance, require an externally pinned canonical instance connected to complete arithmetic data and a documented mapping from physical multiplier residues to variables. A hash on arbitrary CNF alone is not a mathematical equivalence theorem. Flags denying certified equivalence, completeness, unrestricted theorem and new frontier exclusion must remain. For proof receipt clarity report actual executed proof-step count, and document that trailing data after the first empty clause/conflict is ignored (not a proof correctness failure).
- The L=12 exclusion is valid in the stated finite fixed-period prime-pool model, but this case is already a method pilot and does not close Issue #4's global arithmetic realization or prove larger L=55,440 or 65,520. No new frontier count.

Reproduce:
```bash
python -BO sat_oracle.py /path/to/w96/incoming
python -B /path/to/w96/incoming/w96_sat_rup_cert_verifier.py --selftest
python -BO /path/to/w96/incoming/w96_sat_rup_cert_verifier.py --selftest
```
