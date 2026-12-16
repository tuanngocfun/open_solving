"""Candidate whole-stage q=7 replacement. Arguments match q7_budget.py."""
from q7_budget import F,start,head,giveback,budget
from itertools import product
from pathlib import Path
from hashlib import sha256
import subprocess,sys
D=Path(__file__).parent
front=Path(sys.argv[1])
path=front/'stages-five-seven'/'check_stage7_split.py'
print("stage-7 reference script SHA256",sha256(path.read_bytes()).hexdigest())
out=subprocess.check_output([sys.executable,'-B','-S',str(D/'q7_whole_finite.py'),str(front)],text=True)
row=next(s.split() for s in out.splitlines() if s.startswith('combined pointwise minimum '))
finite=F(row[3])
assert finite==F(127273409776257923197,2288885978493576806400)
# 5^c*7^d == 11 modulo 12 iff both exponents are odd.
for c,d in product(range(4),repeat=2):
    assert (pow(5,c,12)*pow(7,d,12)%12==11)==(c%2==d%2==1)
def shapes(kind):
    for a,b,c,d in product(range(17),range(11),range(8),range(1,7)):
        if kind==0 and (a<1 or a>=3 and b):continue
        if kind==1 and (a<2 or b<1):continue
        if kind==2 and (a or b or c%2!=1 or d%2!=1):continue
        e=2**a*3**b*5**c*7**d
        if e<=50000:yield e
raw_totals=[F(11,8)*F(5,4)*F(1,6),F(1,4)*F(5,4)*F(1,6),F(5,24)*F(7,48)]
# Verify exponent-loop bounds cover all e<=50000 by direct division.
for kind,raw in enumerate(raw_totals):
    brute=set()
    for e in range(7,50001,7):
        n=e
        val=[]
        for q in (2,3,5,7):
            s=0
            while n%q==0:n//=q;s+=1
            val.append(s)
        if n!=1:continue
        a,b,c,d=val
        if ((a>=1 and not(a>=3 and b)) if kind==0 else
            (a>=2 and b>=1) if kind==1 else
            (not a and not b and c%2==d%2==1)):
            brute.add(e)
    enumerated=list(shapes(kind))
    assert len(enumerated)==len(set(enumerated)) and set(enumerated)==brute
    print("order shapes",kind,len(brute),"nominal tail",float(raw-sum(F(1,e) for e in brute)))
sums=[raw-sum(F(1,e) for e in shapes(kind)) for kind,raw in enumerate(raw_totals)]
assert min(sums)>0
# Additional rows increase a local charge by at most nominal marginal/(1-delta7).
# Use both reference/distortion inflations, even when not both are needed.
tail=sum(sums)*F(5,4)*F(7,6)*F(100,81)
cap=finite+tail
result=start-head+giveback+cap
pred=F(next(s.split()[2] for s in out.splitlines() if s.startswith("exact predecessor ")))
assert pred==F(127550203649153011837,2288885978493576806400)
pred_result=start-head+giveback+pred+tail
for label,v in [("finite whole-stage q7",finite),("smooth geometric tail",tail),("replacement cap",cap),("provisional full bound",result),("slack",1-result),("no anchor-enumeration total",pred_result),("no anchor-enumeration slack",1-pred_result)]:
    print(label,v,float(v))
assert cap<budget and result<pred_result<1
old_no_det=F(next(s.split()[3] for s in out.splitlines() if s.startswith("exact anchor subsets ")))
assert start-head+giveback+old_no_det+tail>1  # negative control

# Independent intentionally coarse gate: do not use trigger probabilities,
# anchor savings, transverse incidences or determinant improvements at all.
from q7_budget import sch,prime,old
from math import lcm,prod
assert sch[5]==20 and sch[7]==19
assert lcm(old.order(2,71),old.order(3,71))==35
assert (71-1)//35==2
d71=old.row(71)
assert old.direction(d71[5],5)==1 and old.direction(d71[7],7)==2
assert F(7,6)<F(100,81)<F(7,5)
assert F(5,4)/5==F(1,4)
assert 1/(4*F(19,100)*F(81,100))==F(2500,1539)
P=[]
for p in range(5,100002,2):
    if p==71 or not prime(p):continue
    e=lcm(old.order(2,p),old.order(3,p))
    if e<=50000 and p in (e+1,2*e+1) and max(old.factors(e))==7:
        P.append((p,e,old.factors(e)))
P2=set()
for h in (1,2):
    for e in range(7,50001,7):
        p=h*e+1
        if p==71 or not prime(p) or max(old.factors(e))!=7:continue
        if any(pow(g,e,p)!=1 for g in (2,3)):continue
        if any(all(pow(g,e//r,p)==1 for g in (2,3)) for r in old.factors(e)):continue
        P2.add((p,e))
assert set((p,e) for p,e,_ in P)==P2 and len(P)==74
counts=tuple(sum(1 for p,e,_ in P if cond(p,e)) for cond in (
    lambda p,e:p==e+1,lambda p,e:p==2*e+1 and e%2,lambda p,e:p==2*e+1 and e%2==0))
print("finite counts: full / odd index 2 / even index 2",counts)
simple=transverse=F()
forms={p:old.row(p) for p,_,_ in P}
for (p,_,v),(u,_,w) in product(P,repeat=2):
    # Uniform mass of two hits at each prior coordinate is at most the
    # smaller marginal. No parallel/transverse classification.
    den=prod(max(v.get(r,1),w.get(r,1)) for r in (2,3,5))
    z=F(1,den*v[7]*w[7])*F(7,6)**2/F(4*19*81,10000)
    # Allow the punctured uniform reference even for the worst offsets,
    # before applying the stage-5 distortion density cap.
    if 5 in v or 5 in w:z*=F(5,4)*F(25,24)
    simple+=z
    for r in (2,3,5):
        A=forms[p].get(r); B=forms[u].get(r)
        if A and B and old.direction(A,r)!=old.direction(B,r):
            z/=min(v[r],w[r])
    transverse+=z
tail_simple=tail*F(25,24)
simple_cap=simple+tail_simple
simple_result=start-head+giveback+simple_cap
for label,x in [('coarse finite (independent)',simple),('coarse tail',tail_simple),('coarse replacement',simple_cap),('coarse total',simple_result)]:
    print(label,x,float(x))
assert simple_result>1 # control: dropping transversality does not suffice
robust=transverse+tail_simple
robust_result=start-head+giveback+robust
for label,x in [('transverse finite',transverse),('transverse replacement',robust),('transverse total',robust_result)]:
    print(label,x,float(x))
assert robust>budget and robust_result>1
assert robust_result-F(1381971486672195,10**16)==F(6623948921772101288293204771882003,7242178291327332864000000000000000)
print("negative control: the previously reported 0.9146348868 used a cumulative head")
