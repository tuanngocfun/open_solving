"""Independent reverse-side graph cover count and direct mod-q^2 witnesses."""
import ast,re,sys
from pathlib import Path
from collections import Counter
base=Path(sys.argv[1])
A=(1,2,11,12); B=(0,1,2,3,4,5,8,9,10,11,12)
C=(0,1,2,6,7,11,12);D=(4,5,6,7,8,9); orig=(A,B,C,D)
q=13
E={((a+b)%q,(a+2*b)%q) for a in A for b in B}
counts=Counter()
for mask in range(1<<q):
    dd={i for i in range(q) if mask>>i&1}
    cc={c for c,d in E if d not in dd}
    if not all(any(c not in cc and z==d for c,z in E) for d in dd):continue
    if not all(c in cc or d in dd for c,d in E):raise ValueError("bad graph cover")
    counts[len(cc)+len(dd)]+=1
if dict(counts)!={13:3,14:7,15:35,16:54,17:157,18:138,19:5}:raise ValueError(counts)
print("PASS reverse D-mask graph count",sorted(counts.items()))
def check(q,m,mp,S,T,retained=False,extra=None):
    if mp%q!=m:raise ValueError("slope")
    if not all(len(s)==len(set(s)) and all(0<=x<q*q for x in s) for s in T):raise ValueError("residue set")
    proj=tuple(set(x%q for x in s) for s in T)
    orig=tuple(set(s) for s in S)
    if retained:
        if not all(s<=t for s,t in zip(orig,proj)):raise ValueError("projection")
    else:
        if proj[:2]!=orig[:2]:raise ValueError("A/B projection")
    if extra is not None and sum(map(len,T))-sum(map(len,S))!=extra:raise ValueError("extra")
    n=sum((a+b)%(q*q) in T[2] or (a+mp*b)%(q*q) in T[3] for a in T[0] for b in T[1])
    if n!=len(T[0])*len(T[1]):raise ValueError("coverage")
    return n,proj
s=next(x for x in (base/'bridge/arbitrary_cd.log').read_text().splitlines() if x.startswith("FOUND"))
mp=int(s.split("m_prime ")[1].split()[0]); T=ast.literal_eval(s.split("lifted sets ")[1].split(" sizes ")[0])
n,proj=check(q,2,mp,orig,T)
if sum(map(len,T[2:]))!=15:raise ValueError("not 15")
print("PASS arbitrary direct witness",n,"C/D total",sum(map(len,T[2:])))
for line in (base/'bridge/independent_four.log').read_text().splitlines():
    if not line.startswith("Four-extra witness"):continue
    nproj=int(line.split("count ")[1].split()[0])
    match=re.search(r" : (\(.*?\)) (\d+) (\(\(.*\)\)) tested",line)
    if match is None:raise ValueError(line)
    mp=int(match.group(2));T=ast.literal_eval(match.group(3))
    n,proj=check(q,2,mp,orig,T,True,4)
    if sum(len(set(t)-set(s)) for s,t in zip(orig[2:],proj[2:]))!=nproj:raise ValueError("projection count")
    print("PASS four-extra direct witness new C/D projection slots",nproj, n)
for line in (base/'lift/four_extra_landscape.log').read_text().splitlines():
    if not line.startswith("ORBIT4") or " min4 " not in line:continue
    key=ast.literal_eval(line.split(") ",1)[0].removeprefix("ORBIT4 ")+")")
    q,m,*shape=key
    S=ast.literal_eval(line.split(" base ")[1].split(" witness ")[0])
    ex,mp,T=ast.literal_eval(line.split(" witness ")[1])
    n,proj=check(q,m,mp,S,T,True,4)
    if any(set(t)!=set(s) for s,t in zip(S,proj)):raise ValueError("fixed projection")
    print("PASS fixed four-extra direct witness",key,mp,n,tuple(map(len,T)))
