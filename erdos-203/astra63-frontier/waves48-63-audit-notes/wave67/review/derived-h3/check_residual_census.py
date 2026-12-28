"""Verify the exact K0 list against the Wave66 pinned 511-pair geometry TSV."""
import csv,json,sys
from pathlib import Path
from math import comb,isqrt
ROOT=Path(__file__).resolve().parent
if len(sys.argv)!=3: raise SystemExit("usage: check_residual_census.py WAVE66_CENSUS_TSV WAVE67_SUMMARY_JSON")
p,summary=map(Path,sys.argv[1:])
def need(x,msg):
 if not x:raise ValueError(msg)
rows=list(csv.DictReader(p.open(),delimiter="\t"))
need(len(rows)==511,"census size")
def K(A,B,C,D,m,q):
 if min(A,B,C,D)<0 or A+B!=C+D:return 0
 return sum(comb(C,B-j)*comb(D,j)*pow(m,j,q) for j in range(max(0,B-C),min(B,D)+1))%q
candidates=set()
seen=set()
for r in rows:
 row,a,b,c,d,q,m,k0,det=map(int,(r[k] for k in ("row","a","b","c","d","q","m","K0_mod_q","M1_cd_det")))
 key=row,a,b,c,d,q,m
 need(key not in seen,"duplicate pair");seen.add(key)
 need(c+d==a+b-2 and m not in (0,1) and 0<m<q,"census shape")
 need(K(a-1,b-1,c,d,m,q)==k0,"K0 mismatch")
 v1=(K(a-2,b-1,c-1,d,m,q)*K(a-1,b-2,c,d-1,m,q)-K(a-2,b-1,c,d-1,m,q)*K(a-1,b-2,c-1,d,m,q))%q
 need(v1==det,"det mismatch")
 if k0==0 and r["geometry_filter"]=="NOT_FILTERED":
  need(a%q and b%q and det,"translation preconditions")
  need(all(q%d0 for d0 in range(2,isqrt(q)+1)),"composite residual q")
  candidates.add(key)
shipped=json.loads(summary.read_text())["candidates"]
need(len(shipped)==10 and len(candidates)==10,"candidate count")
need(candidates=={(r["row"],*r["tuple"],r["q"],r["m"]) for r in shipped},"candidate mismatch")
print("511/511 K0 and determinant recomputed; 10/10 residual candidates match; residual q trial primes and centering preconditions pass.")
