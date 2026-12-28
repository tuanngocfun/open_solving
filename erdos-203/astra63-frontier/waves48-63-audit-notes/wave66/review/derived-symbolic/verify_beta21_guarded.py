#!/usr/bin/env python3
"""Generic Q(m) normalized h1=0, v2!=0: independent nonidentity witnesses.
No imported Wave65 code. All arithmetic is exact modulo two verified primes.
This does not exclude arbitrary finite-field slopes, nor all normalization cases.
"""
import argparse
from collections import Counter
from math import comb, isqrt


def require(condition, detail):
    if not condition:
        raise RuntimeError(detail)


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def rref(A, p):
    A = [[x % p for x in row] for row in A]
    n, m = len(A), len(A[0])
    piv = []
    for j in range(m):
        i = len(piv)
        row = next((k for k in range(i, n) if A[k][j]), None)
        if row is None:
            continue
        A[i], A[row] = A[row], A[i]
        inv = pow(A[i][j], -1, p)
        A[i] = [v * inv % p for v in A[i]]
        for k in range(n):
            if i != k:
                factor = A[k][j]
                A[k] = [(v - factor*w) % p for v, w in zip(A[k], A[i])]
        piv.append(j)
    return A, piv


def complete_h_above_degree(H, col, n, k, p):
    # If H(t) is the generating function for complete homogeneous coefficients
    # of n roots, 1/H(t) has degree n. Reconstruct reciprocal coefficients
    # from the already-solved h_j and use H(t)*E(t)=1.
    require(k > n, 'recurrence used within active range')
    E = [1]
    for j in range(1, n+1):
        E.append(-sum(E[i]*H[j-i][col] for i in range(j)) % p)
    return -sum(E[i]*H[k-i][col] for i in range(1, n+1)) % p


def audit_tuple(shape, p, m, check_zero):
    a, b, c, d = shape
    def coeff(u, v, n, l):
        # [x^u y^v] (x+y)^n (x+my)^l, via first factor's y power.
        if min(u, v, n, l) < 0 or u+v != n+l:
            return 0
        return sum(comb(n,i)*comb(l,v-i)*pow(m,v-i,p)
                   for i in range(max(0, v-l), min(v,n)+1)) % p
    def matrix(k, active):
        out = []
        for t in range(k+1):
            i, j = a-1-k+t, b-1-t
            row = (coeff(i+k,j,c,d), coeff(i,j+k,c,d),
                   coeff(i,j,c-k,d), coeff(i,j,c,d-k))
            out.append([v for flag,v in zip(active,row) if flag])
        return out
    R, piv = rref(matrix(2, [True]*4), p)
    require(len(piv) == 3, f'{shape}: M2 rank {len(piv)}')
    free = next(j for j in range(4) if j not in piv)
    v = [0]*4
    v[free] = 1
    for row, j in enumerate(piv):
        v[j] = -R[row][free] % p
    H = {0: [1]*4, 1: [0]*4, 2: v}
    zero_checks = 0
    if check_zero:
        # Optional linear rank-only check for the first-nonzero-weight argument.
        # Does not by itself prove the original polynomial equations imply that
        # all-zero coefficient data are forbidden; that needs the set model.
        for k in range(3, max(shape)+1):
            active = [n>=k for n in shape]
            _, zp = rref(matrix(k,active),p)
            require(len(zp)==sum(active), f'{shape} M{k} rank {len(zp)}/{sum(active)}')
            zero_checks += 1
    for k in range(3, max(shape)+2):
        active = [n>=k for n in shape]
        hk = [0]*4
        for j,n in enumerate((a,b)):
            if k>n:
                hk[j]=complete_h_above_degree(H,j,n,k,p)
        H[k] = hk
        rhs = []
        for t in range(k+1):
            i,j = a-1-k+t,b-1-t
            value = 0
            # All four weight indices, INCLUDING odd weights. Active unknown
            # current-weight entries remain zero and are represented in M_k.
            for da in range(k+1):
                ua=H[da][0]
                if not ua: continue
                for db in range(k-da+1):
                    ub=H[db][1]
                    if not ub: continue
                    for dc in range(k-da-db+1):
                        uc=H[dc][2]
                        dd=k-da-db-dc
                        ud=H[dd][3]
                        if uc and ud:
                            value += ua*ub*uc*ud*coeff(i+da,j+db,c-dc,d-dd)
            rhs.append(-value % p)
        A = matrix(k,active)
        nc = sum(active)
        R,piv = rref([r+[v] for r,v in zip(A,rhs)],p)
        if nc in piv:
            require(len(piv)==nc+1, f'{shape}: M{k} rank deficient inconsistency')
            return k, zero_checks
        require(len(piv)==nc, f'{shape}: M{k} active matrix underdetermined')
        for row,col in enumerate(j for j,x in enumerate(active) if x):
            hk[col]=R[row][-1]
        if k%2:
            require(not any(hk), f'{shape}: nonzero odd coefficients')
    raise RuntimeError(f'{shape}: no obstruction')


def run(p,m,beta_min,beta_max,check_zero):
    require(is_prime(p), f'{p} is not prime')
    require(1<m<p, 'invalid slope')
    hist = Counter()
    zeros = 0
    shapes = [(a,b,c,d) for b in range(beta_min,beta_max+1)
              for a in range(3,b+1) for d in range(2,(a+b-2)//2+1)
              for c in [a+b-2-d]]
    # Independent census from all admissible degree values, not same loop bounds.
    expected = {(a,b,c,d) for b in range(beta_min,beta_max+1)
                for a in range(3,b+1) for c in range(2,a+b-2)
                for d in [a+b-2-c] if 2<=d<=c}
    require(len(shapes)==len(set(shapes)) and set(shapes)==expected,'shape census mismatch')
    for shape in shapes:
        w,nz = audit_tuple(shape,p,m,check_zero)
        hist[w]+=1
        zeros+=nz
    require(sum(hist.values())==len(expected),'incomplete obstruction census')
    print(f'p={p} m={m} beta={beta_min}..{beta_max} tuples={len(shapes)} M2_rank3={len(shapes)} histogram={dict(sorted(hist.items()))} survivors=0')
    if check_zero:
        print(f'optional first-nonzero rank checks: {zeros} full-column-rank matrices')
    if (beta_min,beta_max)==(21,21):
        require(hist==Counter({4:263,6:2,8:2,10:2,12:2}),'beta21 histogram mismatch')
        if check_zero:
            require(zeros==6118,'beta21 zero-rank count mismatch')
    if (beta_min,beta_max)==(3,20):
        require(hist==Counter({4:1528,6:26,8:18,10:10,12:2}),'beta3..20 histogram mismatch')
        if check_zero:
            require(zeros==25827,'beta3..20 zero-rank count mismatch')
    if (beta_min,beta_max)==(20,20):
        require(hist==Counter({4:236,6:2,8:2,10:2,12:1}),'beta20 histogram mismatch')
    if (beta_min,beta_max)==(3,19):
        require(hist==Counter({4:1292,6:24,8:16,10:8,12:1}),'beta3..19 histogram mismatch')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--beta-min',type=int)
    parser.add_argument('--beta-max',type=int)
    parser.add_argument('--prime',type=int,default=1000000007)
    parser.add_argument('--slope',type=int,default=1234567)
    parser.add_argument('--check-zero-rank',action='store_true')
    args=parser.parse_args()
    if args.beta_min is None and args.beta_max is None:
        run(1000000007,1234567,21,21,args.check_zero_rank)
        run(1000000009,2345678,21,21,args.check_zero_rank)
        run(1000000007,1234567,3,20,args.check_zero_rank)
    else:
        require(args.beta_min is not None and args.beta_max is not None and 3<=args.beta_min<=args.beta_max<=21,'provide beta range 3..21')
        run(args.prime,args.slope,args.beta_min,args.beta_max,args.check_zero_rank)
    print('PASS: generic normalized nonzero-v2 obstruction witnesses only')

if __name__=='__main__':
    main()
