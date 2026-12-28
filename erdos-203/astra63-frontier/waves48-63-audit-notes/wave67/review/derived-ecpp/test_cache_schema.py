#!/usr/bin/env python3
"""Regression tests for actual W66 cache format and semantic checks."""
import copy
import hashlib
import importlib.util
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from load_w66_cache_guarded import load_pinned_cache,PIN

def require(c,m):
    if not c:
        raise ValueError(m)

def expect_reject(label,fn):
    try:
        fn()
    except ValueError as exc:
        print("PASS rejected",label,str(exc).splitlines()[0])
        return
    raise RuntimeError("accepted unexpected fixture "+label)

def main():
    require(len(sys.argv)==3,"Usage: test_cache_schema.py old_loader.py regenerated_cache.json")
    spec=importlib.util.spec_from_file_location("old",sys.argv[1])
    old=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(old)
    valid=Path(sys.argv[2])
    raw=valid.read_bytes()
    data=load_pinned_cache(valid)
    print("PASS authentic schema regenerated fixture 48/511/218")
    expect_reject("W67 actual schema (regression confirmed)",lambda:old.load_pinned_h3_cache(valid,PIN,expected_live=218))
    with TemporaryDirectory() as td:
        p=Path(td)/"fixture.json"
        def emit(d):
            payload=json.dumps(d,separators=(",",":")).encode()
            p.write_bytes(payload)
            return hashlib.sha256(payload).hexdigest()
        # A regenerated trusted digest is used only in synthetic tests of schema checks;
        # actual calls use the hardcoded historical pin and reject any changed bytes.
        wrong_schema={"tested":[[r[0],r[2],r[3],r[4],r[5],0] for r in data["tested"]],"live":[None]*218}
        sha=emit(wrong_schema)
        out=old.load_pinned_h3_cache(p,sha,expected_live=218)
        require(out["live"]==218,"wrong schema regression")
        print("CONFIRMED W67 accepts wrong layout plus 218 null LIVE records (with supplied digest)")
        expect_reject("wrong schema",lambda:load_pinned_cache(p,sha))
        mutations=[
            ("duplicate tested",lambda d:d["tested"].__setitem__(1,d["tested"][0])),
            ("wrong row id",lambda d:d["tested"][0].__setitem__(0,49)),
            ("malformed sharp tuple",lambda d:d["tested"][0].__setitem__(1,[1,2,3,4])),
            ("wrong bool field",lambda d:d["tested"][0].__setitem__(2,True)),
            ("omitted LIVE",lambda d:d["live"].pop()),
            ("duplicated LIVE",lambda d:d["live"].__setitem__(1,d["live"][0])),
            ("forged LIVE",lambda d:d["live"][0].__setitem__(4,"FAKE")),
            ("wrong detail type",lambda d:d["tested"][0].__setitem__(5,{})),
        ]
        for name,mut in mutations:
            changed=copy.deepcopy(data)
            mut(changed)
            sha=emit(changed)
            expect_reject(name,lambda:load_pinned_cache(p,sha))
        p.write_bytes(raw)
        expect_reject("wrong external digest",lambda:load_pinned_cache(p,"0"*64))
        expect_reject("missing file",lambda:load_pinned_cache(p.with_suffix(".missing")))
        expect_reject("digest trailing newline",lambda:load_pinned_cache(p,PIN+"\n"))
        p.write_bytes(b'{"tested":[],"tested":[],"live":[]}')
        sha=hashlib.sha256(p.read_bytes()).hexdigest()
        expect_reject("duplicate JSON key",lambda:load_pinned_cache(p,sha))
        p.write_bytes(raw+b" ")
        expect_reject("tampering even if otherwise shape-valid",lambda:load_pinned_cache(p))
    print("PASS: 14 malformed/falsified-cache checks rejected by corrected guard; original guard actual-format compatibility fails")
if __name__=="__main__":
    main()
