#!/usr/bin/env python3
"""Finite reference gate. No mathematical claim on primes beyond explicit p_limit."""
from __future__ import annotations
import argparse
from fractions import Fraction
import hashlib
import json
from math import isqrt, lcm
from pathlib import Path
import re
import sys

HEADER = "prime\tord2\tord3\tjoint_order"
MAX_LIMIT = 5_000_000
MAX_BITS = 256
MAX_REF_SIZE = 2_000_000
L_W105 = 1057002999212160000

class GateError(ValueError):
    def __init__(self, code: str, detail: str):
        super().__init__(detail)
        self.code = code

def fail(code, detail):
    raise GateError("ORDER_GATE_" + code, detail)

def scope(period, limit):
    if type(period) is not int or not 1 <= period or period.bit_length() > MAX_BITS:
        fail("SCOPE", "period must be positive integer (<=256 bits)")
    if type(limit) is not int or not 2 <= limit <= MAX_LIMIT:
        fail("SCOPE", "p_limit must be integer in [2,5000000]")

def prime_sieve(limit):
    s = bytearray(b"\1") * (limit + 1)
    s[:2] = b"\0\0"
    for k in range(2, isqrt(limit)+1):
        if s[k]:
            s[k*k : limit+1 : k] = b"\0" * ((limit-k*k)//k+1)
    return s

def prime_factors(n):
    factors=[]
    d=2
    while d*d<=n:
        if n%d==0:
            factors.append(d)
            while n%d==0:
                n//=d
        d += 1 if d==2 else 2
    if n>1:
        factors.append(n)
    return factors

def exact_order(base,p,pf):
    order=p-1
    for q in pf:
        while order%q==0 and pow(base,order//q,p)==1:
            order//=q
    # Independently check minimality criterion, no assert, under -O as well.
    if pow(base,order,p)!=1 or any(pow(base,order//q,p)==1 for q in pf if order%q==0):
        fail("ORDER", f"internal order proof failed p={p} base={base}")
    return order

def census(period, limit):
    scope(period,limit)
    s=prime_sieve(limit)
    rows=[]
    tested=0
    for p in range(5,limit+1,2):
        if not s[p]:
            continue
        tested+=1
        if pow(2,period,p)!=1 or pow(3,period,p)!=1:
            continue
        pf=prime_factors(p-1)
        o2,o3=exact_order(2,p,pf),exact_order(3,p,pf)
        e=lcm(o2,o3)
        if period%e:
            fail("INTERNAL", f"period divisibility failed for {p}")
        rows.append((p,o2,o3,e))
    return rows,tested

def parse_reference_bytes(raw,limit):
    if len(raw)>MAX_REF_SIZE:
        fail("SIZE","reference too large for bounded prototype")
    try:
        lines=raw.decode("ascii").split("\n")
    except UnicodeDecodeError:
        fail("FORMAT","non-ASCII reference")
    if not lines or lines[0]!=HEADER:
        fail("FORMAT","missing exact header")
    if lines[-1]=="":
        lines.pop()
    rows=[]
    seen=set()
    for idx,line in enumerate(lines[1:],2):
        parts=line.split("\t")
        if len(parts)!=4 or any(not re.fullmatch(r"[1-9][0-9]{0,6}",x) for x in parts):
            fail("FORMAT", f"line {idx}: expected four positive canonical decimal integers")
        p,o2,o3,e=map(int,parts)
        if p<5 or p>limit:
            fail("SCOPE", f"line {idx}: p={p} outside [5,{limit}]")
        if p in seen:
            fail("DUPLICATE", f"p={p}")
        seen.add(p)
        if rows and p<=rows[-1][0]:
            fail("FORMAT", "reference primes not strictly increasing")
        rows.append((p,o2,o3,e))
    return rows

def canonical_bytes(rows):
    return (HEADER+"\n"+"".join("\t".join(map(str,r))+"\n" for r in rows)).encode("ascii")

def verify_reference(reference,period,limit):
    scope(period,limit)
    # Single snapshot prevents checking one file then accepting other bytes.
    try:
        if not reference.is_file():
            fail("MISSING","required reference file does not exist")
        with reference.open("rb") as fp:
            raw=fp.read(MAX_REF_SIZE+1)
    except OSError as exc:
        fail("MISSING",str(exc))
    rows=parse_reference_bytes(raw,limit)
    expect,tested=census(period,limit)
    exp={r[0]:r for r in expect}
    for row in rows:
        p,o2,o3,e=row
        if p not in exp:
            fail("INELIGIBLE",f"p={p} is composite or not in the exact period pool")
        if row!=exp[p]:
            fail("ORDER",f"p={p}, got {row[1:]}, exact {exp[p][1:]}")
    missing=sorted(set(exp)-{r[0] for r in rows})
    if missing:
        fail("INCOMPLETE",f"{len(missing)} missing primes; first={missing[0]}")
    if rows!=expect:
        fail("MISMATCH","reference rows differ from independently regenerated census")
    exact_sum=sum((Fraction(1,e) for _,_,_,e in expect),Fraction())
    receipt={"scope":"ALL_PRIMES_P_LE_LIMIT_WITH_EXACT_JOINT_ORDER_DIVIDING_L",
             "period":period,"p_limit":limit,"tested_primes_ge5":tested,
             "eligible_count":len(expect),"exact_sum_inv_e":str(exact_sum),
             "reference_sha256":hashlib.sha256(raw).hexdigest(),
             "canonical_rows_sha256":hashlib.sha256(canonical_bytes(expect)).hexdigest(),
             "reference_verified":True,"complete_finite_scope":True,
             "unrestricted_scope":False}
    return receipt, expect

def report_contract(report,mode,verified_count):
    """Check report acceptance contract only; do not treat flags as a proof.
    Caller must separately execute/authenticate producer and computation.
    """
    if mode=="joint":
        r=report["tsv_verification"]
        if r.get("checked") is not True or r.get("exact_match") is not True:
            fail("REPORT","joint reference unchecked or mismatched")
        if any(type(r.get(k)) is not int or r[k]!=verified_count for k in ("expected_count","computed_count")):
            fail("REPORT","joint counts differ from independently verified reference")
    elif mode=="density":
        p=report["ultra_hp19_5m_pool"]
        r=p["M60_reproduction"]
        if type(p.get("L")) is not int or p["L"]!=L_W105:
            fail("REPORT","density period mismatch")
        if p.get("reproduction_exact_match") is not True:
            fail("REPORT","density reproduction mismatched")
        if type(r.get("population")) is not int or r["population"]!=verified_count:
            fail("REPORT","density population differs from independently verified reference")
        if (any(type(r.get(k)) is not int or r[k] != v for k, v in
                (("M", 60), ("groups", 308), ("center_states", 5005), ("worst_U_size", 1700))) or
                r.get("bound")!="3761064367820154163/3337904208038400000" or
                r.get("strict_excluded") is not False):
            fail("REPORT","density claimed reference fields mismatch W105")
    else:
        fail("REPORT","unknown report mode")
    # This is consistency of metadata only, NOT authenticated evidence.
    return {"mode":mode,"claimed_report_fields_consistent":True,
            "report_computation_independently_verified_by_this_gate":False}

def parse_json_strict(raw):
    def pairs(ps):
        d={}
        for k,v in ps:
            if k in d:
                fail("REPORT","duplicate JSON key")
            d[k]=v
        return d
    def reject_constant(x):
        fail("REPORT","invalid JSON constant: "+x)
    return json.loads(raw,object_pairs_hook=pairs,parse_constant=reject_constant)

def main(argv=None):
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--reference",type=Path,required=True)
    ap.add_argument("--period",type=int,required=True)
    ap.add_argument("--p-limit",type=int,required=True)
    ap.add_argument("--report",type=Path)
    ap.add_argument("--report-mode",choices=("joint","density"))
    args=ap.parse_args(argv)
    try:
        if (args.report is None)!=(args.report_mode is None):
            fail("REPORT","--report and --report-mode required together")
        if args.report is not None and (args.period,args.p_limit)!=(L_W105,MAX_LIMIT):
            fail("SCOPE","W105 report contract applies to exact original scope only")
        receipt,_=verify_reference(args.reference,args.period,args.p_limit)
        if args.report is not None:
            if not args.report.is_file():
                fail("MISSING","required report file missing")
            with args.report.open("rb") as fp:
                raw=fp.read(MAX_REF_SIZE+1)
            if len(raw)>MAX_REF_SIZE:
                fail("SIZE","report too large")
            report=parse_json_strict(raw)
            receipt["report_contract"]=report_contract(report,args.report_mode,receipt["eligible_count"])
        print(json.dumps({"status":"PASS","receipt":receipt},sort_keys=True))
        return 0
    except GateError as exc:
        print(json.dumps({"status":"FAIL","code":exc.code,"detail":str(exc)},sort_keys=True))
        return 1
    except (OSError,ValueError,TypeError,KeyError,AttributeError,IndexError) as exc:
        print(json.dumps({"status":"FAIL","code":"ORDER_GATE_INPUT","detail":str(exc)},sort_keys=True))
        return 1

if __name__=="__main__":
    raise SystemExit(main())
