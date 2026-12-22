#!/usr/bin/env python3
"""Independent ledger consistency audit. Does not generate phase scores."""
import importlib.util, pathlib, sys, json, math
from fractions import Fraction
P = pathlib.Path
root=P(__file__).resolve().parents[3]
spec=importlib.util.spec_from_file_location("old_gate",root/"w17audit/deliver/check_ledgers.py")
old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
file=root/"w21audit/w18/Erdos203_Wave18_Council_Results/01_division1_repairs/path_i_repaired_576.jsonl"
old.EXPECTED["ledger_path_i_repaired_576.jsonl"]=(16652,358,2)
rows=old.read(file)
result=old.gate(rows,"ledger_path_i_repaired_576.jsonl")
f=math.prod(Fraction(m-1,m) for m in (1210,4352,6348,6816))
for r in rows:
    for p in ("","case1_"):
        n=r[p+"tail_only_w_last"]*f
        expected=n.numerator//n.denominator-r[p+"horizon"]
        if r[p+"cons_horizon_gap"] != expected: raise ValueError("exact branch gap disagrees")
result["exact_branch_gap_checks"]=len(rows)*2
print(json.dumps(result,sort_keys=True))
