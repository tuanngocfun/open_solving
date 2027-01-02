#!/usr/bin/env python3
from __future__ import annotations
import json
from math import isqrt,lcm
from pathlib import Path
import subprocess,sys,tempfile
from exact_order_gate import HEADER,canonical_bytes,census

HERE=Path(__file__).resolve().parent
SCRIPT=HERE/"exact_order_gate.py"
DEFAULT_W105=HERE.parents[1]/"repo/erdos-203/astra63-frontier/waves48-63-audit-notes/wave105/source"
FLAGS=["-B"]+["-O"]*sys.flags.optimize
def require(x,msg):
    if not x: raise RuntimeError(msg)

def oracle(period,limit):
    rows=[]
    for p in range(5,limit+1):
        if any(p%d==0 for d in range(2,isqrt(p)+1)):continue
        oo=[]
        for a in (2,3):
            x=a%p;k=1
            while x!=1:
                x=x*a%p;k+=1
            oo.append(k)
        e=lcm(*oo)
        if period%e==0:rows.append((p,*oo,e))
    return rows

def cli(ref,period,limit,expected_code,report=None,mode=None):
    cmd=[sys.executable,*FLAGS,str(SCRIPT),"--reference",str(ref),"--period",str(period),"--p-limit",str(limit)]
    if report is not None:
        cmd+=["--report",str(report),"--report-mode",mode]
    p=subprocess.run(cmd,capture_output=True,text=True,check=False)
    j=json.loads(p.stdout)
    require((p.returncode==0)==(expected_code=="PASS"),(cmd,p.returncode,j))
    require(j.get("status")=="PASS" if expected_code=="PASS" else j.get("code")=="ORDER_GATE_"+expected_code,(expected_code,j))
    return {"expected":expected_code,"exit":p.returncode,"result":j}

def main():
    src=Path(sys.argv[1]) if len(sys.argv)>1 else DEFAULT_W105
    cases={}
    independent=0
    for period in range(1,151):
        for limit in (2,5,20,50,101,211):
            expect=oracle(period,limit)
            given,_=census(period,limit)
            require(given==expect,(period,limit,given,expect))
            independent+=1
    with tempfile.TemporaryDirectory() as td:
        d=Path(td)
        out=d/"test.tsv"
        # Small complete pool independently brute enumerated.
        good=oracle(60,100)
        require(good and good[0]==(5,4,4,4),"small test reference assumption")
        def test(name,raw,code,period=60,limit=100):
            out.write_bytes(raw)
            cases[name]=cli(out,period,limit,code)
        test("exact_small",canonical_bytes(good),"PASS")
        test("empty_true",canonical_bytes([]),"PASS",1,100)
        test("empty_false",canonical_bytes([]),"INCOMPLETE")
        test("drop_one",canonical_bytes(good[:-1]),"INCOMPLETE")
        test("wrong_order",canonical_bytes([(5,20,20,20),*good[1:]]),"ORDER")
        # Reproduce W105 defect shape: pow(2,28,5)==pow(3,28,5)==1;
        # order=28 divides declared period but true order=4.
        test("w105_inflated_28",canonical_bytes([(5,28,28,28)]),"ORDER",1057002999212160000,100)
        test("zero_order",(HEADER+"\n5\t0\t0\t0\n").encode(),"FORMAT")
        test("noncanonical_int",(HEADER+"\n05\t4\t4\t4\n").encode(),"FORMAT")
        test("wrong_joint",canonical_bytes([(5,4,4,8),*good[1:]]),"ORDER")
        test("composite",canonical_bytes([(9,6,6,6)]),"INELIGIBLE")
        test("period_mismatch",canonical_bytes(good),"INELIGIBLE",1)
        test("out_of_scope",canonical_bytes([(101,100,100,100)]),"SCOPE")
        test("duplicate",canonical_bytes([good[0],*good]),"DUPLICATE")
        test("blank_row",(HEADER+"\n\n").encode(),"FORMAT")
        test("bad_header",b"p\tord2\tord3\te\n","FORMAT")
        test("too_large",canonical_bytes([]),"SCOPE",60,5000001)
        cases["missing_reference"]=cli(d/"absent.tsv",60,100,"MISSING")
        # Actual complete 5M candidate archive.
        source_ref=src/"w103_ultra_hp19_pool_5m.tsv"
        cases["real_w105_5m"]=cli(source_ref,1057002999212160000,5000000,"PASS")
        cases["stock_joint_unchecked"]=cli(source_ref,1057002999212160000,5000000,"REPORT",src/"track6_joint_order_report.json","joint")
        cases["stock_density_report_contract"]=cli(source_ref,1057002999212160000,5000000,"PASS",src/"track7_crt_density_report.json","density")
        report=d/"report.json"
        density=json.loads((src/"track7_crt_density_report.json").read_text())
        density["ultra_hp19_5m_pool"]["reproduction_exact_match"]=False
        report.write_text(json.dumps(density))
        cases["density_false_reference_flag"]=cli(source_ref,1057002999212160000,5000000,"REPORT",report,"density")
        joint=json.loads((src/"track6_joint_order_report.json").read_text())
        joint["tsv_verification"].update(checked=True,exact_match=False,expected_count=2190)
        report.write_text(json.dumps(joint))
        cases["joint_false_reference_flag"]=cli(source_ref,1057002999212160000,5000000,"REPORT",report,"joint")
        # Synthetic fully consistent metadata shows contract is not authentication.
        joint["tsv_verification"]["exact_match"]=True
        report.write_text(json.dumps(joint))
        cases["joint_consistency_only"]=cli(source_ref,1057002999212160000,5000000,"PASS",report,"joint")
        cases["missing_report"]=cli(source_ref,1057002999212160000,5000000,"MISSING",d/"missing.json","joint")
    print(json.dumps({"status":"PASS","independent_small_census_comparisons":independent,"cli_cases":len(cases),"tests":cases},indent=2,sort_keys=True))
if __name__=="__main__":
    main()
