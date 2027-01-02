# W106 red-team exact-order gate

Track9 stock toy test does reject four numerically equal floats under both flags, but implements its own validator instead of importing or invoking the actual anchor gate in W105-followup. The anchor gate's density metadata fields M, groups, center_states, worst_U_size accept numerically equal floats because Python numeric equality is cross-type. The gate already distinguishes report consistency from authenticated evidence and this bug does not invalidate the actual independently regenerated 5M census.

The review copy exact_order_gate.py applies one minimal predicate (strict int type before equality), preserving the named report schema. repair.diff shows the two removed lines and three inserted lines. stock_order_gate.py is an exact copy of the prior anchor. The new regression invokes both real programs against the original 5M TSV and density report, varies one field at a time, and checks explicit exit/status. It also tests both actual report_contract functions on six mutation classes per field. Old suite is copied unchanged (explicit source path passed). No production gate or repository modified.

Commands from this directory, with SOURCE pointing to wave105/source in repository:
```sh
python -B test_actual_repairs.py "$SOURCE"
python -BO test_actual_repairs.py "$SOURCE"
python -B test_exact_order_gate.py "$SOURCE"
python -BO test_exact_order_gate.py "$SOURCE"
```

This addresses the MINOR validator defect only. W106 overall remains HOLD, historical provenance and H3 not resolved by a metadata patch.

Results: both modes byte-identical for the toy checks, actual gate mutation suites and prior regression. Actual report_contract: 24 mutants stock/patched comparisons; stock accepts all 4 equal numeric float variants, patched rejects all 24 mutants; original passes both. Real 5M CLI: 10 executions per mode, all outcomes as expected (old four float mutants exit0, repaired four exit1, two intact exit0). Prior suite: 900 oracle/24 CLI cases PASS per mode. 
