"""Reconstruct a bounded-index Wave 11 phase; not the original producer."""
import argparse
import json
import sys
from fractions import Fraction as F
from itertools import accumulate
from math import gcd
from pathlib import Path

import strong_sorted_tail as sst
from wave11_gate_v3 import iroot_ceil, verify_pinned_inputs, validate_w_grid_gate1

ROOT = Path(__file__).resolve().parents[1]
INPUTS = ROOT / "inputs"
S = sst.S
CASES = {
    2: (500000, 7000000, 10668, 999995354014921788, 1000010672014921788, (18, 910)),
    3: (400000, 8000000, 7026, 999983157370231022, 1000006142370231022, (17, 431)),
}

def smooth_23(e):
    for q in (2,3):
        while e%q==0:
            e//=q
    return e==1

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("index", type=int, choices=CASES)
    parser.add_argument("--phase", type=int, default=552)
    args = parser.parse_args()
    verify_pinned_inputs(INPUTS)
    cutoff, H, N, old, after, split = CASES[args.index]
    mdir = INPUTS / "dependencies/mod144"
    sys.path[:0] = [str(mdir), str(INPUTS / "dependencies/verifiers")]
    fb = sst.load_frontier_base(mdir, INPUTS / "dependencies/certificates/cert_cube_5091.json")
    from noncube_lift import lifted, prior
    from noncube_occ_lib import build_grid_144

    def checked_grid(*args):
        result = build_grid_144(*args)
        validate_w_grid_gate1(result[0])
        return result

    K = F(1)
    for q, f in fb.fl.items():
        K *= max(F(1), f**16 / q)
    def cap(R, e):
        numerator = (S*R.numerator)**16 * K.numerator
        denominator = R.denominator**16 * K.denominator * e**15
        return iroot_ceil((numerator+denominator-1)//denominator,16)

    head, tail = [], []
    forms = {g: sorted({sst.r0(u) for u in fb.primitive_type(g)}) for g in sst.DIVS_144}
    all_forms = {u for group in forms.values() for u in group}
    for p in sst.sieve_primes(H):
        if p <= cutoff:
            if p < 5 or p in (17,37) or p in fb.used:
                continue
            e = sst.ord_pair_23(p)
            if (p-1)//e > args.index:
                continue
            u = sst.r0(fb.profile(p,e))
            b = 0 if smooth_23(e) else (1 if gcd(e,144)==1 else 2)
            head.append((b,u,u[0]*sst.pricing_with_locks(fb,p,e)))
            all_forms.add(u)
        else:
            tail.append((p-1)//(2 if p%24 in (1,23) else 1))
            if args.index==3 and (p-1)%3==0:
                e=(p-1)//3
                if pow(2,e,p)==1 and pow(3,e,p)==1:
                    tail.append(e)

    doc=json.loads((INPUTS/"noncube_occ_2401_manifest.json").read_text())
    entries=doc["entries"]
    if len(entries)!=576 or {e["idx"] for e in entries}!=set(range(576)):
        raise RuntimeError("Missing or duplicate phase IDs")
    entry=next(e for e in entries if e["idx"]==args.phase)
    div,mh=sst.compute_phase_hists(entry,fb,prior(),lifted,checked_grid,sorted(all_forms))
    rg={g:max(F(u[0]*mh[u],div) for u in forms[g]) for g in forms}
    if rg[1]!=1:
        raise RuntimeError("Normalized R_1 must equal one")
    tm=sorted((cap(rg[gcd(e,144)],e) for e in tail),reverse=True)
    horizon=max(cap(R,(H+args.index-1)//args.index) for R in rg.values())
    if len(tm)<N+1 or horizon>tm[N]:
        raise RuntimeError("Omitted-tail ranking not closed")
    W=[[],[],tm[:N+1]]
    for b,u,v in head:
        W[b].append(-(-(mh[u]*S*v.numerator)//(div*v.denominator)))
    for w in W:
        w.sort(reverse=True)
    a=sst.build_clipped_pref(W[0],True)
    b=sst.build_clipped_pref(W[1],True)
    c=[0,*accumulate(W[2][:N+1])]
    for n in (N,N+1):
        val, pair=sst.max_split_2ptr(a,b,c,n)
        if (val,pair)!=sst.brute_force_2d(a,b,c,n):
            raise RuntimeError("Fast / exhaustive mismatch")
        print(json.dumps(dict(index=args.index,phase=args.phase,budget=n,numerator=val,
                              split=[*pair,n-sum(pair)],passed=val<sst.S2,
                              horizon=horizon,retained=tm[N])))
        if args.phase==552 and (val,pair)!=((old if n==N else after),split):
            raise RuntimeError("Phase 552 differs from expected exact witness")
        if n==N and val>=sst.S2:
            raise RuntimeError("Claimed excluded budget does not pass")

if __name__=="__main__":
    main()
