#!/usr/bin/env python3
"""Independent exact boundary fixtures, no reliance on verify_u256.py."""
from pathlib import Path
from fractions import Fraction as F
from math import gcd
import tempfile, subprocess,sys
P=Path(__file__).resolve().parent
SRC=P.parents[2]/'src/kernel/kernel_hardened_u256.cpp'
VALID=P.parent/'validate_payload.py'
S=10**24; U128=2**128-1; U64=2**64-1
def ceil(z): return -(-z.numerator//z.denominator)
def check(c,m):
    if not c: raise ValueError(m)
def case(q, factors_a, factors_b, v1,v2, grad1,grad2, rn,rd,td, an,ad):
    def row(facs,v,g):
        d=1; masks=0
        for r,powr,g1,g2 in facs:
            d*=r**powr;masks|=1<<r
        h=int(bool(masks&((1<<5)|(1<<7))))
        n=sum(r not in {5,7} for r,*_ in facs)
        check(d*q**v<=10**9,'fixture outside domain')
        return [f'0 0 {h} {n} {v} {d} {g[0]} {g[1]} {masks} {len(facs)}']+[f'{r} {v} {r**v} {a} {b} {r**v}' for r,v,a,b in facs]
    lines=[f'{q} 2 1 1 0 0 {S}',f'{rn} {rd} {td}']+row(factors_a,v1,grad1)+row(factors_b,v2,grad2)+['0 2',f'0 0 {an} {ad}']
    a={r:(v,x,y) for r,v,x,y in factors_a}; b={r:(v,x,y) for r,v,x,y in factors_b}
    support=set(a)|set(b); k=bool(support&{5,7})+len(support-{5,7})
    den=q**(v1+v2)
    detratio=F(1)
    for r in support:
        e1,x1,y1=a.get(r,(0,0,0)); e2,x2,y2=b.get(r,(0,0,0)); mm=r**min(e1,e2)
        den*=r**max(e1,e2)
        detratio*=F(gcd(x1*y2-x2*y1,mm),mm)
    z=F(S,den)*F(20,17)**k
    lo,hi=(int(2*z),ceil(2*z)) if k else (2*int(z),2*ceil(z))
    g_lo=int(F(lo*rn,rd)); g_hi=ceil(F(hi*rn,rd)); aff_hi=ceil(F(hi*an,ad*td))
    charge=ceil((aff_hi if aff_hi<g_lo else g_hi)*detratio)
    crossed=(grad1[0]*grad2[1]-grad2[0]*grad1[1])%q!=0
    shallow=(v1==v2==1); mix=(v1==1)!=(v2==1)
    expected=(charge,charge if shallow and crossed else 0,2 if shallow and crossed else 0,charge if mix else 0,charge if mix and crossed else 0,charge if v1>1 and v2>1 else 0)
    return '\n'.join(lines)+'\n',expected

def main():
    cases={
      'wide_den_and_aff_ceil':case(257,[],[],1,1,(1,0),(0,1),U64, U64, U64,U128,U128),
      'max_numerators_and_affine_branch':case(257,[(251,1,250,249)],[(251,1,248,247)],1,2,(1,0),(0,1),U64,U64//4+1,1,U128,U128//3+1),
      'near_billion_order_common_exponent_det':case(11,[(5,8,390624,390623)],[(5,7,78124,78123)],2,1,(1,0),(0,1),U64,U64//4+1,3,U128-1,U128//4+1),
      'zero_source_ratio':case(257,[],[],1,1,(1,0),(0,1),U64,U64,1,0,U128),
      'small_rho_big_aff':case(257,[],[],1,1,(1,0),(0,1),1,U128,1,U128, U128//4+1),
      'max_common_modulus':case(11,[(7,9,40353606,40353605)],[(7,8,5764800,5764799)],1,1,(1,0),(0,1),U64,U64,1,U128,U128),
    }
    with tempfile.TemporaryDirectory() as d:
        bin=Path(d)/'kernel'; subprocess.run(['g++','-O3','-Wall','-Wextra','-Werror','-std=c++17',str(SRC),'-o',str(bin)],check=True)
        for name,(payload,expected) in cases.items():
            p=subprocess.run([sys.executable,'-B','-O',str(VALID),str(bin)],input=payload,text=True,capture_output=True,check=True)
            actual=tuple(map(int,p.stdout.split()))
            check(actual==expected,(name,actual,expected)); print(name,actual,'PASS')
if __name__=='__main__':main()
