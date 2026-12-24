import itertools as I, json, math
from pathlib import Path
Q=29; N=56
BASE=Path(__file__).resolve().parents[2]/'src'
A45=json.loads((BASE/'w45/W45_S10_q29_pencil/w45_s10_q29_results.json').read_text())
A46=json.loads((BASE/'w46/W46_S10_q29_crack/w46_s10_q29_results.json').read_text())
def req(c,msg):
    if not c:raise ValueError(msg)
def inv(x):return pow(x%Q,-1,Q)
def det(v,w):return v[0]*w[1]-v[1]*w[0]
# derive transformed slopes by expressing third and fourth forms in new basis:
# new coordinates X=lambda U,Y=mu V such that third linear form is X+Y.
def transformed(m,perm):
    f=[(1,0),(0,1),(1,1),(1,m)]
    U,V,W,Z=[f[i] for i in perm]
    b=det(U,V); il=inv(b)
    lam=det(W,V)*il%Q; mu=det(U,W)*il%Q
    alpha=det(Z,V)*il%Q; beta=det(U,Z)*il%Q
    return beta*lam*inv(alpha*mu)%Q
perms=list(I.permutations(range(4)))
slopes={m:[transformed(m,p) for p in perms] for m in range(2,Q)}
def orb(T):
    return {tuple(T[i] for i in p)+(m,) for p,m in zip(perms,slopes[T[-1]])}
def canon(T):
    return min(orb(T),key=lambda r:(-r[0],-r[1],-r[2],-r[3],r[4]))
# direct binomial convolution in the y degree; H=[x^(q-1-a)y^(q-1-b)](x+y)^c(x+my)^d.
def H(T):
    a,b,c,d,m=T;k=Q-1-b
    return sum(math.comb(c,k-j)*math.comb(d,j)*pow(m,j,Q) for j in range(max(0,k-c),min(d,k)+1))%Q
allcanon=set()
for a,b,c in I.product(range(1,Q),repeat=3):
    d=N-a-b-c
    if not (a>=b>=c>=d>=1):continue
    for m in range(2,Q):
        T=(a,b,c,d,m)
        if H(T)==0:
            cand=canon(T)
            if all(H(t)==0 for t in orb(cand)):
                allcanon.add(cand)
req(len(allcanon)==562,len(allcanon))
def cover(Ac,Bc,C,D,m):
    L=list(map(set,(Ac,Bc,C,D)))
    req(sum(map(len,L))==N,('line count',L))
    req(all(len(s)==len(u) and all(0<=x<Q for x in s) for s,u in zip(L,(Ac,Bc,C,D))),('invalid line offsets',L))
    a,b,c,d=L
    req(all(x in a or y in b or (x+y)%Q in c or (x+m*y)%Q in d for x,y in I.product(range(Q),repeat=2)),('uncovered',L,m))
    T=tuple(map(len,L))+(m,)
    return canon(T)
rect=set()
for r1 in range(1,15):
    for r2 in range(r1,15):
        ac=list(range(2*r1,Q));bc=list(range(2*r2,Q))
        c=[(2*j+1)%Q for j in range(r1+r2-1)]
        d=[2*j%Q for j in range(-(r2-1),r1)]
        rect.add(cover(ac,bc,c,d,Q-1))
req(len(rect)==98,len(rect));req(rect<=allcanon,'rectangle outside census')
surv={tuple(r['canon']):r for r in A45['orbit_records']}
req(len(surv)==198 and set(surv)<=(allcanon-rect),'survivors')
w44elim=allcanon-rect-set(surv);req(len(w44elim)==266,len(w44elim))
w45elim={can for can,r in surv.items() if not r['status'].startswith('OPEN')}
w45wit=set()
for w in A45['new_2x_odd_d1_family_witnesses']:
    al,be,c,d,m=w['alpha_beta_c_d_m']
    ca=cover(list(range(al,Q)),list(range(be,Q)),list(range(1,c+1)),[0],m)
    req(ca==tuple(w['canon']),'w45 d1 canonical mismatch')
    if w['in_198_w44_survivors']:w45wit.add(ca)
for w in A45['extra_2xk_single_cycle_witnesses_in_198']:
    a,b,c,d,m=w['perm']; al,be=Q-a,Q-b
    req(al==2 and be==c+d,'2xk params')
    y=0;yc=[];yd=[]
    for _ in range(c): yc.append(y);y=(y-1)%Q
    for _ in range(d): yd.append(y);y=(y-inv(m))%Q
    req(y==0 and len(set(yc+yd))==be,'cycle')
    ca=cover(list(range(2,Q)),sorted(set(range(Q))-set(yc+yd)),yc,[m*x%Q for x in yd],m)
    req(ca==tuple(w['canon']),'w45 cycle canonical mismatch')
    w45wit.add(ca)
req(len(w45wit)==44,len(w45wit));req(len(w45elim)==12,len(w45elim));req(not w45elim&w45wit and (w45elim|w45wit)<=set(surv),'w45 partition')
open142=set(surv)-w45elim-w45wit;req(len(open142)==142,len(open142))
w46elim={tuple(r['canon']) for r in A46['m2m4_m6_check']['eliminated']}
w46wit=set()
for w in A46['new_witnesses']:
    m=(w['alpha_beta_c_d_m'] if 'alpha_beta_c_d_m' in w else w['rep_c_d_m'])[-1]
    ca=cover(w['A_c'],w['B_c'],w['C'],w['D'],m)
    req(ca==tuple(w['canon']),'w46 witness orbit mismatch')
    w46wit.add(ca)
req(len(w46wit)==56,len(w46wit));req(len(w46elim)==29,len(w46elim));req(not w46elim&w46wit and (w46elim|w46wit)<=open142,'w46 partition')
open57=open142-w46elim-w46wit
req(open57==set(map(lambda r:tuple(r['canon']),A46['still_open_orbits'])) and len(open57)==57,len(open57))
for s in [allcanon,rect,set(surv),w44elim,w45elim,w45wit,open142,w46elim,w46wit,open57]:
    req(all(canon(x)==x for x in s),'noncanonical')
print('Exact S4 linear-basis orbit universe',len(allcanon))
print('W44 105 reconstructed witnesses',len(rect),'distinct; reported excluded complement',len(w44elim),'survivors',len(surv))
print('W45 reconstructed 13 family + 38 cycle witnesses (44 distinct among prior survivors)', len(w45wit),'reported eliminated',len(w45elim),'open',len(open142))
print('W46 stored witnesses independent all 841 points',len(w46wit),'reported eliminated',len(w46elim),'remaining',len(open57))
print('Open membership exact match; elimination proofs not independently replayed in this script.')
