#!/usr/bin/env python3
"""Finite exact checks of the normalized coefficient recurrence in Q(m).
Check both balanced even c=d=2k and odd c=d=2k+1 families for k=2..6.
No claim of a uniform finite-characteristic theorem or formal all-k induction.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, factorial
import sympy as sp
from sympy.polys.matrices import DomainMatrix

m=sp.Symbol('m')
F=sp.ZZ.frac_field(m)

def need(cond, msg):
    if not cond: raise ValueError(msg)

@lru_cache(None)
def coeff(i,j,c,d):
    if min(i,j,c,d)<0 or i+j!=c+d: return F.zero
    # [x^i y^j] (x+y)^c (x+my)^d; use binomial in x powers
    data={(d-l,):comb(c,i-l)*comb(d,l) for l in range(max(0,i-c),min(i,d)+1)}
    return F.from_sympy(sp.Poly.from_dict(data,m,domain=sp.ZZ).as_expr())

def deg_lc(f):
    if not f: return None,Fraction(0)
    num,den=f.numer,f.denom
    return num.degree()-den.degree(),Fraction(int(num.LC),int(den.LC))

def check(shape,k):
    a,b,c,d=shape
    H={0:[F.one]*4,1:[F.zero]*4}
    def matrix(w):
        cols=[j for j,n in enumerate(shape) if w<=n]
        mat=[]
        for t in range(w+1):
            i,j=a-1-w+t,b-1-t
            row=[coeff(i+w,j,c,d),coeff(i,j+w,c,d),coeff(i,j,c-w,d),coeff(i,j,c,d-w)]
            mat.append([row[col] for col in cols])
        return cols,mat
    def reciprocal_val(w,col,n):
        need(w>n, 'inactive recurrence requires weight above degree')
        E=[F.one]
        for t in range(1,n+1):
            E.append(-sum((E[j]*H[t-j][col] for j in range(t)), F.zero))
        return -sum((E[j]*H[w-j][col] for j in range(1,n+1)),F.zero)
    cols,M2=matrix(2)
    # explicitly solve with h2,A=1 (nonzero generic first coordinate)
    MM=[r[1:] for r in M2]; yy=[-r[0] for r in M2]
    D2=DomainMatrix(MM,(3,3),F)
    need(D2.det()!=F.zero,'normalization determinant vanishes')
    RR,piv=DomainMatrix([r+[v] for r,v in zip(MM,yy)],(3,4),F).rref()
    need(piv==(0,1,2),'base solve rank')
    H[2]=[F.one]+[RR[r,3].element for r in range(3)]
    # Genuine pole at m=1 by direct numeric specialization of base Cramer matrices.
    def eval1(v):
        return int(sp.Poly(v.as_expr(),m).eval(1))
    MM1=sp.Matrix([[eval1(x) for x in row] for row in MM])
    YY1=sp.Matrix([eval1(x) for x in yy])
    numerator=sp.Matrix.hstack(MM1[:,0],MM1[:,1],YY1).det()
    expected_pole=6*comb(c+d+1,4)
    need(MM1.det()==0 and numerator==expected_pole,'pole identity')
    # Check simple denominator zero: derivative of unnormalized M2 determinant at m=1
    det=D2.det().as_expr()
    need(sp.diff(det,m).subs(m,1)!=0,'pole not simple')
    L=comb(c+1,4)
    for w in range(3,2*k+3):
        cols,M=matrix(w)
        hk=[F.zero]*4
        for j,n in enumerate((a,b)):
            if w>n:
                hk[j]=reciprocal_val(w,j,n)
        H[w]=hk
        R=[]
        for t in range(w+1):
            i,j=a-1-w+t,b-1-t
            z=F.zero
            for da in range(w+1):
                if not H[da][0]: continue
                for db in range(w-da+1):
                    if not H[db][1]: continue
                    for dc in range(w-da-db+1):
                        dd=w-da-db-dc
                        if H[dc][2] and H[dd][3]:
                            z+=H[da][0]*H[db][1]*H[dc][2]*H[dd][3]*coeff(i+da,j+db,c-dc,d-dd)
            R.append(-z)
        A=[row+[v] for row,v in zip(M,R)]
        mat=DomainMatrix(M,(w+1,len(cols)),F)
        aug=DomainMatrix(A,(w+1,len(cols)+1),F)
        need(mat.rank()==len(cols), f'weight {w} rank')
        if w==2*k+2:
            need(cols==[1] and aug.rank()==2,'terminal obstruction')
            t=w-2
            minor=M[t][0]*R[t+1]-M[t+1][0]*R[t]
            order,lc=deg_lc(minor)
            lc_expected=Fraction(-2*L**(k+1),factorial(k))
            need(order==2*d+k and lc==lc_expected,f'wrong terminal LC {shape}: {order,lc} != {2*d+k,lc_expected}')
            break
        need(aug.rank()==len(cols),f'early inconsistency {shape} at {w}')
        sol,piv=aug.rref()
        need(piv==tuple(range(len(cols))),f'wrong pivot set {shape} at {w}')
        for i,j in enumerate(cols): hk[j]=sol[i,len(cols)].element
        # Verify every original unreduced row after solving, not just reduced subsystem.
        need(all(sum((x*hk[j] for x,j in zip(row,cols)),F.zero)==v for row,v in zip(M,R)),f'bad replay w={w}')
        if w%2:
            need(not any(hk),f'odd coefficients nonzero {shape} at {w}')
        else:
            need(hk[0]==F.one,'a_even recurrence')
    for r in range(1,k+1):
        deg_b,lc_b=deg_lc(H[2*r][1])
        deg_c,lc_c=deg_lc(H[2*r][2])
        deg_d,lc_d=deg_lc(H[2*r][3])
        need((deg_b,lc_b)==(r,Fraction((-L)**r,factorial(r))),'b valuation')
        need(deg_c is None or deg_c<r,'c valuation')
        need((deg_d,lc_d)==(3*r,Fraction(L**r,factorial(r))),'d_hat valuation')
    print(f'k={k} tuple={shape} L={L} all original rows/leading valuations PASS terminal_deg={order} normalized_lc={lc} Cramer_at_m1={numerator}',flush=True)

if __name__=='__main__':
    for k in range(2,7):
        check((3,4*k-1,2*k,2*k),k)
        check((3,4*k+1,2*k+1,2*k+1),k)
    print('10 finite Q(m) checks PASS; pole identity verified at each shape.')
