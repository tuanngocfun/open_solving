#!/usr/bin/env python3
"""Independent direct witness and singular-branch reconciliation."""
import argparse, collections, importlib.util, json
from pathlib import Path
def need(ok,msg):
    if not ok:raise ValueError(msg)
def read(p):return json.loads(p.read_text())
def key(r):return tuple(r["shape"]),r["q"],r["m"]
def coefficient(shape,m,q,k,t,j):
    a,b,c,d=shape
    ds=[0]*4;ds[j]=k
    u=a-1-k+t+ds[0];v=b-1-t+ds[1];c-=ds[2];d-=ds[3]
    if min(u,v,c,d)<0 or u+v!=c+d:return 0
    p=[1]
    for mult in [1]*c+[m]*d:
        p=[(x+mult*y)%q for x,y in zip(p+[0],[0]+p)]
    return p[v] if v<len(p) else 0
def rank(M,q):
    M=[r[:] for r in M];r=0
    for j in range(len(M[0])):
        h=next((i for i in range(r,len(M)) if M[i][j]%q),None)
        if h is None:continue
        M[r],M[h]=M[h],M[r];f=pow(M[r][j],-1,q)
        M[r]=[x*f%q for x in M[r]]
        for i in range(r+1,len(M)):
            f=M[i][j]
            M[i]=[(x-f*y)%q for x,y in zip(M[i],M[r])]
        r+=1
    return r
def main():
    p=argparse.ArgumentParser();p.add_argument("--repo",required=True);p.add_argument("--roots",required=True);p.add_argument("--out",required=True);a=p.parse_args()
    b=Path(a.repo)/"erdos-203/astra63-frontier/waves48-63-audit-notes";R=Path(a.roots)
    S=read(b/"wave83/review/roots/t04_live.json");I=read(R/"independent.json")
    need(I==read(b/"wave82/review/roots/independent.json"),"alternate finite histories")
    covers=[];keys=[];counts=[];singular=[]
    spec=importlib.util.spec_from_file_location("pinned_h4_peer",b/"wave82/review/council/rank2_peer.py")
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    for label,ilabel,n,ne in (("specialization_78_partition","specialization78",78,74),("exceptions_8_partition","exceptions8",8,4)):
        src=S[label];alt={key(x):x for x in I[ilabel]}
        raw=[key(x) for cat in ("proven_inconsistent","genuine_local_cover","undecided") for x in src[cat]]
        need(len(raw)==len(set(raw))==n and set(raw)==set(alt),"row census")
        keys.append(set(raw))
        need(len(src["proven_inconsistent"])==ne and len(src["genuine_local_cover"])==4 and not src["undecided"],"partition")
        for row in src["proven_inconsistent"]:
            x=alt[key(row)];need(x["nonzero2"]==["eliminated",row["eliminated_at_w"]],"nonzero v2")
            need(x["zero2_nonzero3"][0] in ("impossible_nonzero3","eliminated"),"nonzero v3")
            if x["zero2_zero3"][0]=="all_roots_zero":continue
            need(x["zero2_zero3"]==["nonunique",4],"unexpected singular branch")
            pair=[list(module.h4_branch(x["shape"],x["q"],x["m"],v)) for v in (False,True)]
            need(pair==[["all_roots_zero",14],["eliminated",8]],"singular failure")
            need(pair==[x["zero2_zero3_h4zero"],x["zero2_zero3_h4nonzero"]],"singular reconciliation")
            singular.append({"shape":x["shape"],"q":x["q"],"m":x["m"],"h4zero":pair[0],"h4nonzero":pair[1]})
        for row in src["genuine_local_cover"]:
            shape,q,m=key(row);w=row["witness"];A,B,C,D=[set(w[i]) for i in "ABCD"]
            need(list(shape)==[len(w[i]) for i in "ABCD"]==[len(z) for z in (A,B,C,D)],"shape")
            need(all(0<=v<q for z in (A,B,C,D) for v in z),"range")
            ct=collections.Counter(((x+y)%q in C,(x+m*y)%q in D) for x in A for y in B)
            need(ct[False,False]==0,"uncovered")
            need([ct[True,False],ct[False,True],ct[True,True]]==[w["sum_only"],w["diff_only"],w["both"]],"pair counts")
            M=[[coefficient(shape,m,q,2,t,j) for j in range(4)] for t in range(3)]
            r=rank(M,q);need(r==row["M2_rank"],"rank")
            covers.append({"shape":list(shape),"q":q,"m":m,"rank":r,"sum_only":ct[True,False],"diff_only":ct[False,True],"both":ct[True,True],"uncovered":0})
        counts.append({"total":n,"eliminated":ne,"covers":4,"undecided":0})
    need(not keys[0]&keys[1] and len({key(x) for x in covers})==8,"cross-ledger overlap")
    ref=read(R/"inherited_direct_witnesses.json");need(ref["covers"]==covers,"specialist coverage")
    need(read(R/"direct_rank.json")==read(b/"wave83/review/canonical/direct_rank.json"),"canonical ranks")
    need(read(R/"char0_sympy.json")==read(b/"wave83/review/canonical/char0_sympy.json"),"canonical char0")
    P=json.loads((R/"m3_cert_peer.jsonl").read_text().splitlines()[-1]);need(P==read(b/"wave83/review/canonical/reconciled.json")["certificate_peer"],"canonical certs")
    A=set(range(-4,5))-{0};B=set(range(-5,6));C={0,1,-1,2,-2,3,-3,4,-4,6,-6,8,-8};D={-3,-1,1,3}
    need(len(A)*len(B)==88 and all(x+y in C or x-y in D for x in A for y in B),"integer witness")
    out={"status":"PASS","source":"pinned W83 T04/T06; fresh direct product-polynomial matrix and h4 peer","partitions":counts,"ledger_overlap":0,"covers":covers,"singular_branches":singular,"total_pairs":sum(x["sum_only"]+x["diff_only"]+x["both"] for x in covers),"integer_witness_pairs":88,"canonical_rank":read(R/"direct_rank.json"),"certs":P}
    Path(a.out).write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out,indent=2))
if __name__=="__main__":main()
