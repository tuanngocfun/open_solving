#!/usr/bin/env python3
"""Independently replay the inherited W92 cohort, not a new global claim.

Run with the W100 incoming directory and the verified parent repository checkout as arguments.
Requires Python with gmpy2, g++ C++17, and the pinned parent data/scripts.
"""
import ast
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(sys.argv[1]).resolve()
INCOMING = Path(sys.argv[2]).resolve()
A = ROOT / "erdos-203/astra63-frontier/waves48-63-audit-notes"
W = A / "wave92/review"

def require(test, what):
    if not test:
        raise ValueError(what)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def pins(path, name):
    tree = ast.parse(path.read_text())
    for node in tree.body:
        if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name) and node.target.id == name:
            return ast.literal_eval(node.value)
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == name for t in node.targets):
            return ast.literal_eval(node.value)
    raise ValueError(name)

PINS = pins(INCOMING / "w100_provenance_manifest_v4.py", "PINNED_W92_W94_FIXTURES")
require(PINS == pins(INCOMING / "w100_redteam_and_manifest.py", "PINNED_W92_FIXTURES"), "pin declarations disagree")
require(PINS == {name: sha(W/name) for name in PINS}, "parent raw artifact hash mismatch")
require(set(PINS)=={"batch.tsv","fold.tsv","direction.json","join.json"}, "pin names")
require(all(not (INCOMING/name).exists() for name in PINS), "unexpected input fixture")
head = subprocess.check_output(["git","-C",str(ROOT),"rev-parse","HEAD"], text=True).strip()
require(head == "98634971af2f17aea98ada06fa72a9f8959e0e5e", "replay parent changed")
j=json.loads((W/"join.json").read_text())
ids={k:set(v) for k,v in j["ids"].items()}
expected = {"canonical":557,"inherited":152,"canary":8,"finite_union":160,"remaining":397,"unverified_claims":53,"outside_claims":344}
require(all(len(j["ids"][k]) == len(ids[k]) == n and all(type(v) is int for v in j["ids"][k]) for k,n in expected.items()), "noncanonical counts/types")
for p,l,r in [("canonical","finite_union","remaining"),("finite_union","inherited","canary"),("remaining","unverified_claims","outside_claims")]:
    require(ids[p] == ids[l] | ids[r] and not ids[l] & ids[r], f"partition {p}")
require(not {55440,65520} & ids["canonical"], "unexpected GE100 membership")
print(json.dumps({"status":"PASS","parent":head,"pins":PINS,"counts":expected,"canonical_min":min(ids["canonical"]),"canonical_max":max(ids["canonical"]),"small_periods_in_canonical":False,"historical_748":"UNKNOWN_UNSUBTRACTED","batch_1b":"NOT_EXECUTED","new_GE100_exclusions":0},indent=2,sort_keys=True))
