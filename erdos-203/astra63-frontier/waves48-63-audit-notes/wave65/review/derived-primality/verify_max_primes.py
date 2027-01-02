#!/usr/bin/env python3
"""Independent stdlib checker for bounded Pocklington certificates."""
import csv
import json
from math import gcd
from pathlib import Path
import sys

def need(condition, msg):
    if not condition:
        raise ValueError(msg)

def deterministic_mr64(n):
    if not 2 <= n < 2**64:
        return False
    if n == 2:
        return True
    if n % 2 == 0:
        return False
    t=n-1
    s=0
    while t % 2 == 0:
        s += 1
        t //= 2
    bases=(2,325,9375,28178,450775,9780504,1795265022)
    for b in bases:
        b %= n
        if not b:
            continue
        powers=[pow(b,t,n)]
        for _ in range(1,s):
            powers.append(powers[-1]**2 % n)
        if powers[0] != 1 and n-1 not in powers:
            return False
    return True

def check_certificate(n, cert, checked):
    need(type(n) is int and n>=2, "noncanonical prime")
    if n in checked:
        return
    data=cert.get(str(n))
    need(type(data) is dict, f"missing proof for {n}")
    if data.get("kind")=="mr64":
        need(set(data)=={"kind"} and deterministic_mr64(n),f"failed MR64 proof for {n}")
    elif data.get("kind")=="pocklington":
        need(set(data)=={"kind","factors"} and type(data["factors"]) is list,f"malformed proof for {n}")
        primes=[]
        F=1
        for row in data["factors"]:
            need(type(row) is list and len(row)==3 and all(type(x) is int for x in row),"noncanonical factor entry")
            q,e,a=row
            need(1<q<n and q not in primes and 0<e<=n.bit_length() and 1<a<n,"invalid/duplicate factor or witness")
            check_certificate(q,cert,checked)
            primes.append(q)
            F*=q**e
            need((n-1)%F==0,"not a factor of n-1")
            need(pow(a,n-1,n)==1 and gcd(pow(a,(n-1)//q,n)-1,n)==1,"invalid witness")
        need(F*F>n,f"Pocklington threshold failed for {n}")
    else:
        raise ValueError(f"unknown proof kind for {n}")
    checked.add(n)

def main():
    need(len(sys.argv)==3,"usage: verify_max_primes.py summary.tsv max_primes.json")
    rows=list(csv.DictReader(Path(sys.argv[1]).open(),delimiter="\t"))
    need(len(rows)==48 and {int(r["idx"]) for r in rows}==set(range(1,49)),"wrong summary")
    expected={int(r["max_bad_prime"]) for r in rows if int(r["max_bad_prime"])>=2**64}
    p=json.loads(Path(sys.argv[2]).read_text())
    proven=p["proved"];unproven=p["unproved"]
    need(all(type(n) is int for n in proven+unproven),"noncanonical target")
    need(len(set(proven+unproven))==len(proven+unproven) and set(proven+unproven)==expected,"target set mismatch or duplicate")
    checked=set()
    for n in proven:
        check_certificate(n,p["certificates"],checked)
    print(f"PASS: {len(proven)} of {len(expected)} reported distinct maxima >=2^64 proved; {len(unproven)} unresolved")
    print(f"Recursive prime proof nodes checked: {len(checked)}")
    print("No conclusion about unproved numbers, or bad primes other than the reported maxima.")
if __name__=="__main__":
    main()
