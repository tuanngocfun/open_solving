#!/usr/bin/env python3
"""Fail-closed integrity + ledger consistency wrapper, NOT a mathematical proof replay.
Inputs are known Wave20 manifest/verifier and the staged Wave16–19 archive files.
No symlinks outside the staging tree. Preserve upstream verifier unchanged.
"""
from pathlib import Path, PurePosixPath
import argparse, hashlib, json, subprocess, sys
from fractions import Fraction
from math import prod
MANIFEST_SHA="273efe209a2bcde48f053f51fa1c85003fd67499e85e73eeba7e480ef5416024"
VERIFIER_SHA="cece48c0dc95248f07a6759aa433872f557dde25e2f94e28acb030816f5592a5"
IDS={"a_pure_ip2_path_i_16652", "b_pure_ip3_path_g_10169","c_cube_225k_p37_8841","d_global_b0b_integer_ball_3_068630","e_w19a05_joint_q57_dual_lp"}
S=10**18

def need(ok,msg):
    if not ok:raise ValueError(msg)
def pairs(items):
    out={}
    for k,v in items:
        need(k not in out,"duplicate JSON key: "+k)
        out[k]=v
    return out
def invalid_constant(v):raise ValueError("nonfinite JSON: "+v)
def read_json(s):return json.loads(s,object_pairs_hook=pairs,parse_constant=invalid_constant)
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def isint(x):return type(x) is int and x>=0

def path_inside(root,rel):
    need(type(rel) is str and rel and "\\" not in rel and ":" not in rel,"invalid relative path")
    p=PurePosixPath(rel)
    need(not p.is_absolute() and all(k not in ("..",".","") for k in p.parts) and p.as_posix()==rel,"path escape/noncanonical")
    result=(root/rel).resolve(strict=True)
    need(result.is_relative_to(root) and result.is_file(),"resolved path not within staging root")
    return result

def scores(r,n,p):
    a,b=r[p+"val_N"],r[p+"val_N1"]
    need(isint(a) and isint(b) and a<S<=b, "adjacent score threshold")
    for name,k in (("split_N",n),("split_N1",n+1)):
        v=r[p+name];need(type(v) is list and len(v)==3 and all(isint(x) for x in v) and sum(v)==k,"split budget "+p+name)

def audit_ledger(path,is_I):
    rows=[read_json(line) for line in path.read_text().splitlines()]
    need(len(rows)==576 and len({r['phase'] for r in rows})==576 and all(isint(r['phase']) for r in rows) and set(range(576))=={r['phase'] for r in rows},"phase coverage")
    expected=16651 if is_I else 10168
    f=prod(Fraction(m-1,m) for m in (1210,4352,6348,6816))
    for r in rows:
        n,c=r['max_pass_N'],r['case1_max_pass_N']
        need(isint(n) and n>0 and isint(c) and c>n and r['case2_eff_N']==n and r['residual_max_pass_N']==n-1 and r['case1_dominates_case2'] is True,"case budget")
        need(r['binding_branch']==("ENV1" if is_I else "case2"),"binding branch")
        scores(r,n-1,"")
        scores(r,c,"case1_")
        for p in ("","case1_"):
            h,w,g=(r[p+k] for k in ("horizon","tail_only_w_last","horizon_gap"))
            need(all(isint(x) for x in (h,w,g)) and w>h and g==w-h, "horizon gap")
            if is_I:
                v=w*f
                need(r[p+"cons_horizon_gap"]==v.numerator//v.denominator-h>0,"conservative gap")
        need(type(r['bf_verified']) is bool,"BF flag")
        if is_I:
            need(r["branches_covered"]==32 and r["cert_LB"]==n+1 and r["min_horizon_gap_all_branches"]==min(r["cons_horizon_gap"],r["case1_cons_horizon_gap"]),"envelope fields")
            need(r["bf_branches_verified"]==(["ENV0:01111","ENV1:11111"] if r['bf_verified'] else []),"BF branch")
        else:
            need(r['case1_bf_verified'] is r['bf_verified'] and r['case2_bf_verified'] is r['bf_verified'],"BF branch")
            need(isint(r['e_floor']) and r['e_floor']>0,"e_floor")
    ranked=sorted(rows,key=lambda r:(r['max_pass_N'],-r['val_N'],r['phase']))
    need({r['phase'] for r in ranked[:10]}=={r['phase'] for r in rows if r['bf_verified']},"BF wrong set")
    need(ranked[0]["max_pass_N"]==expected and ranked[0]["phase"]==358,"binding target")
    print(f"STRICT ledger PASS {path.name} 576 rows; LB={expected+1}, binding=358, structural only")

def verify(manifest,root,verifier):
    root=root.resolve(strict=True)
    need(sha(manifest)==MANIFEST_SHA,"manifest hash (release pin) changed")
    need(sha(verifier)==VERIFIER_SHA,"upstream verifier hash changed")
    data=read_json(manifest.read_text())
    need(data["erdos_203_status"]=="OPEN","not OPEN")
    arts=data["artifacts"]; ids=[a["id"] for a in arts]
    need(len(ids)==len(IDS) and set(ids)==IDS,"required unique artifact IDs")
    count=0; checked=set()
    for a in arts:
        need(a["status"]=="RELEASE","bad artifact status")
        files=a["files"]
        need(files,"empty paths")
        paths=[]
        for rec in files:
            rel=rec["rel_path"];p=path_inside(root,rel)
            need(rel not in checked,"duplicate artifact path")
            checked.add(rel); paths.append(rel)
            need(p.stat().st_size==rec["size_bytes"] and sha(p)==rec["sha256"],"artifact bytes changed: "+rel)
            count+=1
        if a["id"] in ("a_pure_ip2_path_i_16652", "b_pure_ip3_path_g_10169"):
            rel=a["expected"]["ledger_file"]
            need(rel in paths,"ledger not hash-pinned")
            audit_ledger(path_inside(root,rel),a["id"].startswith("a_"))
    need(count==32,"32 pinned paths required")
    ret=subprocess.run([sys.executable,"-O",str(verifier),"--manifest",str(manifest),"--root",str(root)])
    need(ret.returncode==0,"upstream verifier failed")
    print("PASS: pinned manifest + 32 verified paths + 1152 strict ledger rows. No model score regeneration.")

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--manifest",type=Path,required=True);p.add_argument("--root",type=Path,required=True);p.add_argument("--verifier",type=Path,required=True)
    a=p.parse_args()
    try:verify(a.manifest,a.root,a.verifier)
    except (ValueError, KeyError, TypeError, OSError, json.JSONDecodeError) as exc:
        print(f"FAIL CLOSED: {exc}",file=sys.stderr);return 1
    return 0
if __name__=="__main__":sys.exit(main())
