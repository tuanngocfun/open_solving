# Wave 100 independent propositional verification

**Verdict: RELEASE (strict RUP component within tested mathematical scope).**

A fresh independent truth-table oracle evaluated 7,070 finite CNFs: all 522 subsets of the canonical non-tautological clauses on 0–2 variables; 5,000 seeded small formulas including repeated literals and tautologies (seed 100127); 1,500 dense formulas on 3–8 variables with no units/repeated literals; and 48 root-conflict ordering cases. Every one of 2,982 SAT models satisfied every clause. All 4,088 UNSAT instances had a valid strict reverse-unit-propagation certificate, replayed by an independent set-based unit/conflict oracle (5,025 proof additions). All 4,088 proof receipts also matched between the submitted Python and separately compiled C++17 checker. The compiler used -O3 -std=c++17 -Wall -Wextra -Werror.

The RUP correctness argument is independent of search heuristics: assuming the negation of a candidate clause, each listed active clause must either force a single remaining unknown literal or be false. If it is false, the assumed negation plus previously entailed clauses is inconsistent, so the candidate clause is entailed. Deletion leaves a subset of available premises; inductively every available clause is still entailed by the original CNF. Hence an admitted empty clause implies the original CNF is unsatisfiable. A tautological premise does not produce an unsound unit: unless already satisfied, its two opposite unassigned literals prevent a unit or conflict. Duplicate premise literals can be removed without changing the represented clause. This argument applies to strict positive RUP hints, not general RAT or complete LRAT semantics.

Replay (source is extracted incoming directory):
```bash
g++ -O3 -std=c++17 -Wall -Wextra -Werror "$source/w100_rup_lrat_checker.cpp" -o "$scratch/rup_checker"
python3 -B rup_math.py "$source" --cpp-checker "$scratch/rup_checker"
python3 -BO rup_math.py "$source" --cpp-checker "$scratch/rup_checker"
```

The oracle checks finite propositional instances, independent of GCD factor completeness, covering-model translation, and junction-tree bound claims. Proof checker agreement does not establish that a caller's purported CNF represents the intended complete mathematical problem; separate canonical instance-binding verification is required. No large-period exclusion follows from these tests alone.

Both independent execution modes gave byte-identical receipts. The separately run incoming 1,200-formula selftest also passed (629 SAT, 571 UNSAT, zero Python/C++ mismatches or invalid certificates).
