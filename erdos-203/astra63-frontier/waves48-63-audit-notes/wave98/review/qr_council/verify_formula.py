#!/usr/bin/env python3
"""Independent exact oracle for QR circulant determinants and characteristic-q rank."""
from fractions import Fraction
from math import isqrt
import json

def prime(q):
    return q >= 2 and all(q % d for d in range(2, isqrt(q)+1))

def determinant(matrix):
    a = [[Fraction(v) for v in row] for row in matrix]
    det = Fraction(1)
    for i in range(len(a)):
        pivot = next((r for r in range(i,len(a)) if a[r][i]), None)
        if pivot is None:
            return Fraction(0)
        if pivot != i:
            a[i],a[pivot] = a[pivot],a[i]
            det = -det
        v = a[i][i]
        det *= v
        for r in range(i+1,len(a)):
            c = a[r][i] / v
            for j in range(i+1,len(a)):
                a[r][j] -= c*a[i][j]
            a[r][i] = 0
    return det

def rank_mod(m,q):
    a=[r[:] for r in m]
    i=0
    for j in range(len(a[0])):
        k=next((k for k in range(i,len(a)) if a[k][j]%q),None)
        if k is None:
            continue
        a[i],a[k]=a[k],a[i]
        inv=pow(a[i][j], -1,q)
        for k in range(i+1,len(a)):
            c=a[k][j]*inv%q
            for t in range(j,len(a[0])):
                a[k][t]=(a[k][t]-c*a[i][t])%q
        i+=1
        if i == len(a):
            break
    return i

rows=[]
for q in range(3,62,2):
    if not prime(q):
        continue
    k=(q-1)//2
    chi_m1=(-1)**k
    formula=k*Fraction(1-chi_m1*q,4)**k
    qr={x*x%q for x in range(1,q)}
    a=[[int((i-j)%q in qr) for j in range(q)] for i in range(q)]
    d=determinant(a)
    dt=determinant(list(map(list,zip(*a))))
    rank=rank_mod(a,q)
    deletions=[rank_mod([r for i,r in enumerate(a) if i!=j],q) for j in range(q)]
    if not (d == dt == formula and rank == q and set(deletions)=={q-1} and d.denominator==1 and d.numerator%q==k):
        raise ValueError((q,d,dt,formula,rank,deletions))
    rows.append(dict(q=q,det=str(d),det_mod_q=d.numerator%q,rank_mod_q=rank,row_deletions=len(deletions)))
print(json.dumps(dict(status="PASS",prime_count=len(rows),row_deletions=sum(r["row_deletions"] for r in rows),rows=rows),indent=2))
