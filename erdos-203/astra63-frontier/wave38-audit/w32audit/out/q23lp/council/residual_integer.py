"""Independent arithmetic of the q23 residual finite pair kernel, same inherited host coefficients."""
from pathlib import Path
from fractions import Fraction as F
from types import SimpleNamespace as NS
from math import gcd
import json,sys
ROOT=Path(__file__).resolve().parents[4]
HERE=Path(__file__).resolve().parent
src=HERE.parent/'residual.py'
def cdiv(x,y):return -(-x//y)
def require(x,msg):
    if not x:raise ValueError(msg)
def check_payload(args,input,text,capture_output,check):
    # This host is inherited; parse and independently compute all six pair values.
    T=iter(map(int,input.split()))
    q,n,ng,np,ma,mb,S=[next(T) for i in range(7)]
    require(q==23 and n==877 and S==10**24,'header')
    ab={(a,b):tuple(next(T) for i in range(3)) for a in range(ma+1) for b in range(mb+1)}
    its=[]
    for _ in range(n):
        a,b,h,d,k,odd,u,v,mask,L=[next(T) for z in range(10)]
        os={}
        for i in range(L):
            r,rv,rp,ga,gb,mm=[next(T) for z in range(6)]
            require(r not in os and rp==r**rv and mm==rp and gcd(gcd(ga,gb),r)==1,'odd')
            os[r]=(rv,rp,ga,gb,mm)
        require(mask==sum(1<<r for r in os) and d==len(set(os)-{5,7}) and h==bool(set(os)&{5,7}), 'support')
        from math import prod
        require(odd==prod(x[1] for x in os.values()),'odd product')
        its.append((a,b,h,d,k,odd,u,v,os))
    groups=[tuple(next(T) for j in range(2)) for i in range(ng)]
    require(sum(l for s,l in groups)==n and [s for s,l in groups]==[sum(l for s,l in groups[:k]) for k in range(ng)],'partition')
    gp={}
    for _ in range(np):
        x,y,N,D=[next(T) for j in range(4)]
        require((x,y) not in gp and 0<=x<=y<ng and D>0,'gp')
        gp[x,y]=(N,D)
    require(len(gp)==ng*(ng+1)//2 and next(T,None) is None,'gp complete')
    off=cross=count=mixed=mixed_cross=deep=0
    tested=0
    for (g,h),(aN,aD) in gp.items():
        s,l=groups[g]; s2,l2=groups[h]
        for i in range(s,s+l):
            a,b,hh,d,k,odd,u,v,o=its[i]
            for j in range(i+1 if g==h else s2,s2+l2):
                A,B,hh2,d2,k2,odd2,U,V,O=its[j]
                den=q**(k+k2)*odd*odd2
                nf=int(bool(hh or hh2))+d+d2
                ratn=ratd=1
                for r in o.keys()&O.keys():
                    r1,p1,a1,b1,m1=o[r];r2,p2,a2,b2,m2=O[r]
                    den//=min(p1,p2)
                    if r not in (5,7):nf-=1
                    mt=min(m1,m2)
                    ratn*=gcd(a1*b2-a2*b1,mt);ratd*=mt
                if nf==0:ml,mh=2*(S//den),2*cdiv(S,den)
                else:
                    num=2*S*20**nf;dn=17**nf*den
                    ml,mh=num//dn,cdiv(num,dn)
                rn,rd,td=ab[max(a,A),max(b,B)]
                gl=ml*rn//rd;gh=cdiv(mh*rn,rd);ah=cdiv(mh*aN,aD*td)
                val=cdiv((ah if ah<gl else gh)*ratn,ratd)
                off+=val
                if (k==1)!=(k2==1):
                    mixed+=val
                    if (u*V-v*U)%q:mixed_cross+=val
                elif k>1 and k2>1:deep+=val
                if k==1 and k2==1 and (u*V-v*U)%q:cross+=val;count+=2
                tested+=1
    require(tested==n*(n-1)//2,'pair count')
    require(off==2255539178110958457743,'off replay')
    print('python integer all',tested,'unordered pairs PASS off',off, file=sys.stderr)
    return NS(stdout=f'{off} {cross} {count} {mixed} {mixed_cross} {deep}')
# Rather than use stock C++, inject a tiny local subprocess adapter through the copied host source.
text=src.read_text().replace('a={\'__name__\':\'local_replay\'};exec(compile(source,str(src),\'exec\'),a)','a={\'__name__\':\'local_replay\'};exec(compile(source,str(src),\'exec\'),a);a[\'subprocess\']=NS(run=check_payload)')
exec(compile(text,str(src),'exec'))
