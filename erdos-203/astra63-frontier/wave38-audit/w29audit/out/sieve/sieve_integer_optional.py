#!/usr/bin/env python3
"""W30-S5 Trial Sieve 100M..200M Extension (q=29..97).

Pure integer / Fraction arithmetic ONLY. ZERO float literals. python3 -B -O safe.
Read-only over /working_dir/c_f1747e554a7d588a/artifacts/file_generation/ttl=63d/intermediate/.
Extends redteam_w28/tail/tail_sieve.py identically to all 16 Heavy-16 primes q=29..97.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import comb, gcd, lcm, isqrt
from pathlib import Path
import json
import sys
import time

# Only inherited numeric data: exact rho table. The census and integer
# convolution are implemented directly in this file.
with Path(__file__).resolve().with_name("rho_table.json").open() as fp:
    RHO={(x["A"],x["B"]):F(x["rho_exact"]) for x in json.load(fp)["buckets"].values()}

def primes_upto(n):
    p=[]
    for k in range(2,n+1):
        if all(k%d for d in p if d*d<=k):p.append(k)
    return p

def smooth_orders(q, upper):
    prior=primes_upto(q-1)
    def rec(i, n, fac):
        if i == len(prior):
            while n <= upper:
                yield n,fac
                n*=q
            return
        r=prior[i]
        v=0
        while n<=upper:
            yield from rec(i+1,n,fac+((r,v),) if v else fac)
            n*=r
            v+=1
    yield from rec(0,q,())

def branches(a,b):
    if a>=1 and not(a>=3 and b>=1):yield 1
    if (a>=2 and b>=1) or (a==0 and b==0):yield 2

S = 10**24
D = F(20, 17)
INV_D = 1 / D
L = 100_000_000
U = 200_000_000
HEAVY_QS = (29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97)
ALL_TRIAL_PRIMES = (
    13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
    53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
)
GAP_PRE_Q31_97_S = 2803861176583532440473


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def floor_frac(x):
    return x.numerator // x.denominator


def dec_S(x, places=12):
    sign = "-" if x < 0 else ""
    ax = -x if x < 0 else x
    scaled = (ax * (10**places) + S // 2) // S
    ip = scaled // (10**places)
    fp = scaled % (10**places)
    return f"{sign}{ip}.{fp:0{places}d}"


@lru_cache(None)
def f_kern(A, B):
    return RHO[min(A, 4), min(B, 2)] / (2**A * 3**B)


@lru_cache(None)
def is_prime(n):
    if n < 2:
        return False
    if n > 800_000_001:
        raise RuntimeError("MR range")
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for p in (2, 3, 5, 7, 11):
        t = pow(p, d, n)
        if t in (1, n - 1):
            continue
        for _ in range(s - 1):
            t = t * t % n
            if t == n - 1:
                break
        else:
            return False
    return True


@lru_cache(None)
def divfac(fac, is_c2):
    out = [(1, F(1))]
    for r, v in fac:
        if r < 5 or (not is_c2 and r in (5, 7)):
            continue
        scale = F(1) if r in (5, 7) else INV_D
        opts = [
            (r**j, scale * (r**j - r ** (j - 1)) if j > 1 else scale * r - 1)
            for j in range(1, v + 1)
        ]
        if any(x[1] <= 0 for x in opts):
            raise RuntimeError("nonpositive")
        out += [(d * p, hd * hp) for d, hd in out for p, hp in opts]
    return tuple(out)


def c2_exact(q):
    a = F(3 * q, 20)
    n = max(a.numerator // a.denominator + 1, (2 * a.numerator) // a.denominator)
    return (n - a) / (q * F(17, 20) * comb(n, 2))


def run_one(q, include_prior=False, exact_bads=False):
    t0 = time.monotonic()
    RS = tuple(r for r in ALL_TRIAL_PRIMES if r != q)
    require(len(RS) == 19, f"q={q}: expected 19 extra trial divisors")

    # One exact global denominator for all row weights and divisor weights.
    max_exp=lambda r: max(j for j in range(U.bit_length()+1) if r**j <= U)
    W_DEN=17 ** (len(primes_upto(q)) + 1)
    H_DEN=20**len(primes_upto(q))
    for r in primes_upto(q):
        if r>=5:W_DEN*=r**max_exp(r)
    F_DEN=1
    for A in range(max_exp(2)+1):
        for B in range(max_exp(3)+1):
            F_DEN=lcm(F_DEN,f_kern(A,B).denominator)
    def scale_exact(x,den):
        z=x*den
        require(z.denominator==1,"denominator sizing error")
        return z.numerator
    def scaled_f(A,B):return scale_exact(f_kern(A,B),F_DEN)
    m = [defaultdict(lambda: defaultdict(int)) for _ in (0, 1)]
    bad0 = [defaultdict(lambda: defaultdict(int)) for _ in (0, 1)]
    bad1 = [defaultdict(lambda: defaultdict(int)) for _ in (0, 1)]
    hd = [{}, {}]
    n_head = 0
    n_adm = 0
    n_bad = 0
    bad_cls = [0, 0]
    n_orders_head = 0
    n_orders_tail = 0

    for e, fac in smooth_orders(q, U):
        v = dict(fac)
        a = v.get(2, 0)
        b = v.get(3, 0)
        has57 = bool(v.get(5, 0) or v.get(7, 0))
        adm = 0
        badcount = 0
        if 100_000_000 < e <= L and not include_prior:
            continue
        if e <= 100_000_000:
            n_orders_head += 1
            for i in branches(a, b):
                p = i * e + 1
                if gcd(p, 385) != 1:
                    continue
                if (
                    not is_prime(p)
                    or pow(2, e, p) != 1
                    or pow(3, e, p) != 1
                    or any(pow(2, e // r, p) == pow(3, e // r, p) == 1 for r, _ in fac + ((q, 1),))
                ):
                    continue
                adm += 1
                n_head += 1
        else:
            n_orders_tail += 1
            for i in branches(a, b):
                p = i * e + 1
                if gcd(p, 385) != 1:
                    continue
                adm += 1
                n_adm += 1
                if e>L and (any(p % r == 0 for r in RS) or (exact_bads and (not is_prime(p) or pow(2,e,p)!=1 or pow(3,e,p)!=1 or any(pow(2,e//r,p)==pow(3,e//r,p)==1 for r,_ in fac+((q,1),))))):
                    badcount += 1
        n_bad += badcount
        bad_cls[has57] += badcount
        if not adm:
            continue
        w = D ** sum(r >= 11 for r, _ in fac) / F(e // (2**a * 3**b))
        oo = tuple((r, k) for r, k in fac if r >= 5)
        for j in (0, 1):
            wj = scale_exact(w * (D if j == 0 and has57 else 1),W_DEN)
            for d, z in divfac(oo, j == 1):
                hd[j][d] = z
                m[j][d][a, b] += adm * wj
                if badcount:
                    (bad1 if has57 else bad0)[j][d][a, b] += badcount * wj

    accum = [0, 0]
    for j in (0, 1):
        bmap = bad0[j] if j == 0 else bad1[j]
        for d, delta in bmap.items():
            md = m[j][d]
            b0d = bad0[j][d] if j == 1 else {}
            xs=sorted(set(a for a,b in md))
            ys=sorted(set(b for a,b in md))
            # Compress to the observed exponent grid. Finite differences telescope
            # exactly, with f outside the terminal index treated as zero.
            if len(md)*len(delta) < 2*len(xs)*len(ys):
                zz = 0
                for (a,b),x in delta.items():
                    for (a2,b2),mv in md.items():
                        residual=2*mv-delta.get((a2,b2),0)-2*b0d.get((a2,b2),0)
                        require(residual>=0, "negative residual")
                        zz += x*residual*scaled_f(max(a,a2),max(b,b2))
            else:
                def prefix(grid):
                    out=[[0]*(len(ys)+1) for _ in range(len(xs)+1)]
                    for i,a in enumerate(xs,1):
                        for k,b in enumerate(ys,1):
                            out[i][k]=grid.get((a,b),0)+out[i-1][k]+out[i][k-1]-out[i-1][k-1]
                    return out
                x=prefix(delta)
                residual={z:2*mv-delta.get(z,0)-2*b0d.get(z,0) for z,mv in md.items()}
                require(all(t>=0 for t in residual.values()),"negative residual")
                y=prefix(residual)
                zz=0
                for ii,a in enumerate(xs):
                    for kk,b in enumerate(ys):
                        lam=scaled_f(a,b)
                        if ii+1<len(xs): lam-=scaled_f(xs[ii+1],b)
                        if kk+1<len(ys): lam-=scaled_f(a,ys[kk+1])
                        if ii+1<len(xs) and kk+1<len(ys): lam+=scaled_f(xs[ii+1],ys[kk+1])
                        zz+=lam*x[ii+1][kk+1]*y[ii+1][kk+1]
            accum[j] += scale_exact(hd[j][d], H_DEN) * zz

    gain = (accum[0] + D * accum[1]) / (W_DEN**2 * F_DEN * H_DEN)
    gain_S = floor_frac(gain * S)
    C2 = c2_exact(q)
    save_S = floor_frac(C2 * q * q * F(gain_S, 2))
    elapsed_ms = int((time.monotonic() - t0) * 1000)

    divfac.cache_clear()

    return {
        "q": q,
        "L": L,
        "U": U,
        "RS": list(RS),
        "n_orders_head": n_orders_head,
        "n_orders_tail": n_orders_tail,
        "genuine_head": n_head,
        "admitted_tail": n_adm,
        "bad_tail": n_bad,
        "B0": bad_cls[0],
        "B1": bad_cls[1],
        "divisor_counts": [len(m[0]), len(m[1])],
        "gain_M2_S": gain_S,
        "charge_save_S": save_S,
        "elapsed_ms": elapsed_ms,
    }


if __name__ == "__main__":
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument("--shell", choices=["100-200","200-400"],default="100-200")
    parser.add_argument("--include-prior-shell", action="store_true")
    parser.add_argument("--exact-bads", action="store_true")
    parser.add_argument("q", nargs="*", type=int, default=list(HEAVY_QS))
    ns=parser.parse_args()
    if ns.shell=="200-400": L,U=200_000_000,400_000_000
    for q in ns.q:
        if q not in HEAVY_QS:raise ValueError(q)
        r=run_one(q,ns.include_prior_shell,ns.exact_bads)
        r["include_prior_shell"]=ns.include_prior_shell
        r["exact_bads"]=ns.exact_bads
        print(json.dumps(r, sort_keys=True),flush=True)
