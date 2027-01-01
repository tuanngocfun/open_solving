#!/usr/bin/env python3
"""Independent exact check of the *original* normalized binomial columns.
The symbolic identities are over Q; modular cases use only odd primes.
This is not a finite-field covering certificate.
"""
from fractions import Fraction
from itertools import product
from math import comb, factorial
import json
import sympy as sp

def require(ok, label):
    if not ok:
        raise RuntimeError(label)

def binomial_poly(x, n):
    return sp.sympify(sp.prod(x-j for j in range(n)))/sp.Integer(factorial(n))

def normalized_coeff(s, c, d, eps):
    # Coefficient of z^s in (1+z)^c (1+eps*z)^d.
    return sp.expand(sum(binomial_poly(c,s-j)*binomial_poly(d,j)*eps**j for j in range(s+1)))

def det3_cols(a,b,c):
    # Leibniz expansion (independent of symbolic Matrix.det).
    return a[0]*b[1]*c[2]+a[1]*b[2]*c[0]+a[2]*b[0]*c[1]-a[0]*b[2]*c[1]-a[2]*b[1]*c[0]-a[1]*b[0]*c[2]

def orig_columns(c,d,w,m):
    # Direct integer binomial coefficient from (x+y)^c(x+m*y)^d.
    def coefficient(s,cp,dp):
        return sum(comb(cp,s-l)*comb(dp,l)*m**(dp-l)
                   for l in range(max(0,s-cp),min(s,dp)+1))
    return [[coefficient(s,cp,dp) for s in range(3)] for cp,dp in ((c,d),(c-w,d),(c,d-w))]

def main():
    c,d,w,r,e=sp.symbols('c d w r e')
    B,C,D=[[normalized_coeff(s,cp,dp,e) for s in range(3)] for cp,dp in ((c,d),(c-w,d),(c,d-w))]
    Mdet=sp.factor(det3_cols(B,C,D))
    target=w**2*(w+1)*e*(1-e)/2
    require(sp.expand(Mdet-target)==0,'full original determinant')
    det_r=sp.factor(Mdet.subs(w,2*r))
    require(sp.expand(det_r-2*r*r*(2*r+1)*e*(1-e))==0,'r full determinant')
    require(sp.expand(Mdet.subs(e,1))==0,'eps=1 singular')
    B0=[x.subs(e,0) for x in B]; C0=[x.subs(e,0) for x in C]
    W=[0,1,c]
    require(sp.expand(det3_cols(B0,C0,W)+w*(w+1)/2)==0,'normalized W determinant')
    A=[normalized_coeff(s+2,c,d,e) for s in range(3)]
    Br,Cr,Dr=[[x.subs(w,2) for x in X] for X in (B,C,D)]
    numer=sp.factor(det3_cols(Br,Cr,[-x for x in A]))
    require(sp.expand(numer.subs(e,0)-6*binomial_poly(c+1,4))==0,'base Cramer infinity')
    require(sp.expand(numer.subs(e,1)-6*binomial_poly(c+d+1,4))==0,'base pole')
    require(sp.expand(det_r.subs(r,1)-6*e*(1-e))==0,'r=1 denominator')
    require(sp.expand((Dr[2]-Br[2]).coeff(e,1)+2*c)==0,'base first difference')
    # Direct independent arithmetic: for original integer columns, normalization
    # is by powers m^d,m^d,m^(d-w); compare without fractions.
    int_checks=0
    for w0 in range(1,13):
        for c0,d0 in product(range(w0,w0+5),repeat=2):
            for m0 in (-5,-3,-1,1,2,3,5):
                cols=orig_columns(c0,d0,w0,m0)
                det=det3_cols(*cols)
                # m^(3d-w) times w^2(w+1)/2 * (m-1)/m^2
                # w>=1 and d>=w; exponent can be zero but not negative.
                expected=w0*w0*(w0+1)//2*(m0-1)*m0**(3*d0-w0-2)
                require(det==expected,('integer original coefficient',w0,c0,d0,m0,det,expected))
                int_checks+=1
    primes=(3,5,7,11,13,17,19,23,29,31)
    mod_checks=0; singular=0; singular_slope_only=0; singular_char_only=0
    for p in primes:
        for w0 in range(1,25):
            c0=w0+3;d0=w0+1
            for m0 in range(1,p):
                v=det3_cols(*orig_columns(c0,d0,w0,m0))%p
                root=(w0*(w0+1))%p==0 or m0==1
                require((v==0)==root,('modular singular locus',p,w0,m0,v))
                mod_checks+=1
                singular+=root
                singular_slope_only+=(m0==1 and w0*(w0+1)%p!=0)
                singular_char_only+=(m0!=1 and w0*(w0+1)%p==0)
    # Ordinary arithmetic sanity for recurrence and terminal coefficient.
    rec_checks=0; terminal_checks=0
    for k in range(2,25):
        for n in (2*k,2*k+1):
            L=comb(n+1,4); b=[Fraction(1)]; d=[Fraction(1)]
            for r0 in range(1,k+1):
                if r0==1:
                    d.append(Fraction(L));b.append(Fraction(-L))
                else:
                    dr=-sum((r0-j)*b[j]*d[r0-j] for j in range(1,r0))/r0
                    br=-dr-sum(b[j]*d[r0-j] for j in range(1,r0))
                    d.append(dr); b.append(br)
                require((d[-1],b[-1])==(Fraction(L**r0,factorial(r0)),Fraction((-L)**r0,factorial(r0))),('recurrence',k,n,r0))
                rec_checks+=1
            T1=sum((-2*(k+1-j))*b[j]*d[k+1-j] for j in range(1,k+1))
            require(-T1==Fraction(-2*L**(k+1),factorial(k)),('terminal',k,n))
            terminal_checks+=1
    result={'status':'PASS','scope':'original 3x3 binomial matrix identity and conditional char-0 generic even-coefficient recurrence; no finite-field cover exclusion',
        'full_determinant_general_w':str(Mdet),'full_determinant_w2r':str(det_r),
        'Cramer_d_r1_eps0':str(sp.factor(numer.subs(e,0))),
        'Cramer_d_r1_eps1':str(sp.factor(numer.subs(e,1))),
        'integer_column_determinant_checks':int_checks,
        'modular_specialization_checks':mod_checks,'singular_checks':singular,
        'singular_due_slope_only':singular_slope_only,'singular_due_characteristic_only':singular_char_only,
        'recurrence_checks':rec_checks,'terminal_checks':terminal_checks}
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
