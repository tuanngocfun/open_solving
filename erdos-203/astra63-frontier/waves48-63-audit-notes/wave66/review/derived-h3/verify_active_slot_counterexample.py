"""Exact witness invalidating the finite active-slot truncation for A/B moments.

The cover is the q=13 instance of the archived W62 O1(q) family.
No third-party imports. Run: python3 -B -O verify_active_slot_counterexample.py
"""
from itertools import product
from math import comb

Q = 13
M = 2
SETS = (
    {1, 2, 11, 12},
    set(range(Q)) - {6, 7},
    {0, 1, 2, 6, 7, 11, 12},
    {4, 5, 6, 7, 8, 9},
)
T = tuple(map(len, SETS))


def need(ok, detail):
    if not ok:
        raise RuntimeError(detail)


def signed_elementary(values):
    """Coefficients of the reversed monic polynomial prod(1-r*z)."""
    out = [1]
    for r in sorted(values):
        out = [(out[i] if i < len(out) else 0) -
               (r * out[i-1] if i else 0) for i in range(len(out)+1)]
        out = [x % Q for x in out]
    return out


def complete_homogeneous(poly, n):
    """Reciprocal power series: coefficients of 1/prod(1-r*z)."""
    out = [1]
    for k in range(1, n+1):
        out.append(-sum(poly[j]*out[k-j] for j in
                        range(1, min(k,len(poly)-1)+1)) % Q)
    return out


def lagrange_moment(values, j):
    """Direct sum r^(|S|-1+j)/prod_{s!=r}(r-s) over S."""
    ans = 0
    for r in values:
        den = 1
        for s in values - {r}:
            den = den*(r-s) % Q
        ans = (ans + pow(r,len(values)-1+j,Q)*pow(den,-1,Q)) % Q
    return ans


def k(u,v,c,d):
    if min(u,v,c,d)<0 or u+v!=c+d:
        return 0
    return sum(comb(c,v-j)*comb(d,j)*pow(M,j,Q)
               for j in range(d+1) if 0<=v-j<=c) % Q


def matrix(w):
    a,b,c,d=T
    return [[k(a-1-w+j+w*(i==0),b-1-j+w*(i==1),
               c-w*(i==2),d-w*(i==3))
             for i in range(4)] for j in range(w+1)]


def rhs(state,w):
    a,b,c,d=T
    out=[0]*(w+1)
    for terms in product(*[[(j,v[i]) for j,v in state.items() if v[i]]
                           for i in range(4)]):
        ds=[j for j,_ in terms]
        if sum(ds)!=w:
            continue
        da,db,dc,dd=ds
        coef=1
        for _,x in terms:
            coef=coef*x%Q
        for j in range(w+1):
            out[j]=(out[j]-coef*k(a-1-w+j+da,b-1-j+db,c-dc,d-dd))%Q
    return out


def fits(mat,v,r):
    return all((sum(x*y for x,y in zip(row,v))-z)%Q==0
               for row,z in zip(mat,r))


def main():
    a,b,c,d=T
    need(c+d==a+b-2,"not sharp")
    gaps=[(x,y) for x in SETS[0] for y in SETS[1]
          if (x+y)%Q not in SETS[2] and (x+M*y)%Q not in SETS[3]]
    need(not gaps,"not a cover")
    print("q,m,tuple",Q,M,T,"uncovered",len(gaps))
    polys=[signed_elementary(s) for s in SETS]
    mom=[complete_homogeneous(p,15) for p in polys[:2]]
    for i in range(2):
        for j in range(16):
            need(mom[i][j]==lagrange_moment(SETS[i],j),
                 f"Lagrange generating identity failed: {i,j}")
    print("direct Lagrange moments agree at 32 values")
    state={0:(1,)*4}
    for w in range(1,16):
        v=(mom[0][w],mom[1][w],
           polys[2][w] if w<len(polys[2]) else 0,
           polys[3][w] if w<len(polys[3]) else 0)
        mat=matrix(w)
        r=rhs(state,w)
        need(fits(mat,v,r),f"moment equations fail at weight {w}")
        print("w",w,"v",v,
              "nonzero falsely-inactive A/B",
              [i for i in (0,1) if T[i]<w and v[i]])
        if w==6:
            # Wave64/65/66 falsely sets A_6=0, as a=4. Verify no
            # solution exists even with every choice of the B,C,D entries.
            count=sum(fits(mat,(0,*s),r) for s in product(range(Q),repeat=3))
            need(v[0]==7 and count==0,"expected explicit truncation counterexample")
            print("W6 restricted completions with A6=0:",count,
                  "of",Q**3,"; actual A6:",v[0])
        state[w]=v
    need(state[1]==(0,0,0,0),"witness not normalized")
    need(any(state[2]),"witness v2=0")
    print("PASS: valid normalized local cover; truncated A/B slots exclude it.")


if __name__=="__main__":
    main()
