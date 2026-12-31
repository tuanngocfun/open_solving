from pathlib import Path
import json, math, hashlib, sys
from functools import lru_cache
base=Path(__file__).resolve().parent
def check(x,s):
    if not x: raise ValueError(s)
def read(name):
    lines=(base/name).read_text().splitlines()
    vals={int(l):int(h,16) for l,h in map(str.split,lines)}
    check(len(vals)==len(lines)==22 and sorted(vals)==json.loads((base/'cohort.json').read_text())['prior22'],name)
    return vals
@lru_cache(None)
def factors(n):
    d=2; fs={}
    while d*d<=n:
        while n%d==0:
            fs[d]=fs.get(d,0)+1
            n//=d
        d+=1 if d==2 else 2
    if n>1: fs[n]=1
    return fs
def order(p,L):
    t=L
    for q in factors(L):
        while t%q==0 and pow(2,t//q,p)==pow(3,t//q,p)==1:t//=q
    return t
def val(p,L,G):
    check(factors(p)=={p:1} and G%p==0,(L,p))
    z=p
    while G%(p*z)==0:z*=p
    check(pow(2,L,z)==pow(3,L,z)==1 and not(pow(2,L,p*z)==pow(3,L,p*z)==1),(L,p,z))
    return z
gs=read('mods.tsv')
c=Path(sys.argv[1]).read_bytes()
check(hashlib.sha256(c).hexdigest()=='fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d','census')
known={L:{} for L in gs}
for L,p,e in (map(int,row.split()) for row in c.splitlines()):
    if L not in gs:continue
    check(5<=p<=22000000 and p not in known[L] and e==order(p,L),(L,p,e))
    known[L][p]=val(p,L,gs[L])
rows=json.loads((base/"direction.json").read_text())["rows"]
byL={r["L"]:r for r in rows}
check(len(rows)==22 and byL.keys()==gs.keys(),"direction cohort")
out=['L\tknown_n\tresidual\tprime:order:valuation']
for L,G in gs.items():
    a=math.prod(known[L].values())
    R=G//a
    check(G==R*a,L)
    row=byL[L]
    check(G==int(row["gcd_hex"],16) and R==int(row["residual_hex"],16),L)
    check(sorted(row["known"])==sorted([p,order(p,L),factors(z)[p]] for p,z in known[L].items()),L)
    bins={}
    detail=[]
    for p,v in factors(R).items():
        check(p>22000000 and val(p,L,G)==p**v,(L,p))
        d=order(p,L);bins[d]=bins.get(d,1)*p**v
        detail.append(f'{p}:{order(p,L)}:{v}')
    check(sorted((b["d"],int(b["bin_hex"],16)) for b in row["bins"])==sorted(bins.items()),L)
    out.append(f'{L}\t{len(known[L])}\t{R}\t{",".join(detail) or "-"}')
print('\n'.join(out),flush=True)
(base/'mods_residual.tsv').write_text('\n'.join(out)+'\n')
check(gs==read('realgcd.tsv'),'G mismatch')
