"""Checks for transport of the full-order and single-exception replays to hybrids."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"combined-screen/tools"))
from verify_primitive_one_odd_coordinate import census
from verify_primitive_full_order_tail import SCHEDULE
from verify_primitive_unit_shifts import EXPECTED, prime_divisors, single_exception_candidates
from verify_primitive_conditional71 import EXPECTED as CONDITIONAL71

def check(ok,msg):
    if not ok:
        raise ValueError(msg)

def cube_base():
    res={}
    for p in (7,13,17,37):
        live=[(x,y) for x,y in product(range(144),repeat=2) if x%3 or y%3]
        counts=Counter((pow(2,x,5)*pow(3,y,5)%5,
                        pow(2,x,p)*pow(3,y,p)%p) for x,y in live)
        cubes={pow(v,3,p) for v in range(1,p)}
        counts=Counter({(a,b):n for (a,b),n in counts.items() if b in cubes})
        check(len(live)==18432 and len(counts)==4*len(cubes)
              and set(counts.values())=={ {7:576,13:288,17:288,37:96}[p] }
              and {b for a,b in counts}==cubes,"cube-aware forest overlaps")
        res[p]=F(min(counts.values()),len(live))
    check(res=={7:F(1,32),13:F(1,64),17:F(1,64),37:F(1,192)},"anchor overlap")
    rows,tail=census(None)
    check(len(rows)==14,"base census")
    head=sum((F(3,4*e) if e%3==0 else F(1,e) for e,_,_ in rows),F())
    out=head+tail-sum(res.values())
    check(out==F(15870684463,30958682112) < F(569444984779096,10**15),"cube-base charge")
    return out

def check_local():
    for q in (3,5,7):
        n=q*q
        pts=[(x,y) for x,y in product(range(n),repeat=2) if x%q or y%q]
        for j in (1,2):
            d=q**j
            line=lambda v, c: {(x,y) for x,y in pts if (x+v*y-c)%d==0}
            for c in range(0,d,q):
                a=line(0,c); b=line(1,c)
                check(F(len(a),len(pts))==F(q,(q+1)*d),"saturated mass")
                check(not a&b,"saturated transverse pair remains")
            check(F(len(line(0,1)),len(pts))==F(q*q,(q*q-1)*d),"unsaturated mutation")
        for x,y in product(range(4),repeat=2):
            if (x,y)==(2,0):
                check(pow(2,x,5)*pow(3,y,5)%5==4,"A4 inclusion")

def single_exception():
    scale=10**16
    plain=F(EXPECTED[0]+EXPECTED[2]+EXPECTED[3],scale)
    reserve=1-plain
    table={int(q):int(d) for q,d in (s.split() for s in SCHEDULE.read_text().splitlines())}
    limit,heavy,rows=single_exception_candidates(F(2,3)*reserve,table)
    check((limit,len(heavy),max(heavy))==(2602,65,85),"expanded exception census")
    check([(p,e,i) for p,e,i,_ in rows]==[(23,11,2),(47,23,2),(71,35,2),(73,36,2),(431,43,10),(97,48,2)],"candidate list")
    check(all(gcd(e,i)&(gcd(e,i)-1)==0 for p,e,i,w in rows),
          "an odd primary offset could inflate")
    check({p for p,e,i,w in rows if w>=reserve}=={23,47,71},"survivors")
    lines={23:F(9971685603074600,scale),47:F(9794970318103465,scale),
           71:F(CONDITIONAL71[0]+CONDITIONAL71[2]+CONDITIONAL71[3],scale)}
    check(all(b<1 for b in lines.values()),"published one-exception bounds")
    print("Expanded one-exception census:",[(p,e,i,str(w)) for p,e,i,w in rows])
    print("Transported individual deletion bounds:",{p:str(b) for p,b in lines.items()})
    return plain, lines

def cube_three_exceptions(plain, lines, base):
    # The base term alone is lowered. A special deletion's incremental
    # charge is inflated by at most the earlier alterations' caps.
    gain=F(569444984779096,10**15)-base
    other=F(100,3569)
    table={int(q):int(d) for q,d in (s.split() for s in SCHEDULE.read_text().splitlines())}
    worst_factor=F(3,2)*F(7,6)*F(11,10)*F(23,22)
    limit,heavy,rows=single_exception_candidates(other/worst_factor,table)
    check((limit,len(heavy),max(heavy))==(5158,94,115),"cube outsider census")
    check({p for p,_,_,_ in rows}=={23,47,71,73,431,97,601,167,191},"cube candidate list")
    check(all(gcd(e,i)&(gcd(e,i)-1)==0 and all(e%q for q in (7,11,23)) and w<=other
              for p,e,i,w in rows if p not in lines),"cube outsider mass")
    A,D,E,G=plain,lines[23],lines[47],lines[71]
    route={
        "no special":A+3*other,
        "one special":max(lines.values())+2*other,
        "23 and 47":D+F(11,10)*(E-A)+other,
        "71 and 23 or 47":G+F(7,6)*(max(D,E)-A)+other,
        "three special":G+F(7,6)*(D-A)+F(77,60)*(E-A),
    }
    guarded={k:v-gain for k,v in route.items()}
    check(all(v<1 for v in guarded.values()),"cube three-exception upper")
    print("Cube three-exception bounds:",{k:str(v) for k,v in guarded.items()})
    print("Cube worst:",str(max(guarded.values())),max(guarded,key=guarded.get))

if __name__=="__main__":
    check_local()
    base=cube_base()
    print("Cube base:",base)
    cube_three_exceptions(*single_exception(),base)
