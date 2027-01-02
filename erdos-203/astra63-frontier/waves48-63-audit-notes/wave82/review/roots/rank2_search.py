"""Direct local cover search on the two W82 rank-II cases.
Enumerate centered A/B with zero cubic power sum as candidate filter.
Any returned witness is unconditional; an exhaustive failure would require
independent proof of the centered third moment filter.
"""
import argparse,itertools,json
from functools import lru_cache
from pathlib import Path

def masks(q,a,b,m):
    adj=[0]*q
    for x in a:
        for y in b:
            adj[(x+y)%q]|=1<<((x+m*y)%q)
    return tuple(adj)

def vc(adj,c,d,q):
    @lru_cache(None)
    def f(rs,cc,dd):
        if cc<0 or dd<0:return None
        if not any(rs):return (0,0)
        i=max(range(q),key=lambda j:rs[j].bit_count())
        cols=[0]*q
        for z,r in enumerate(rs):
            while r:
                bit=r&-r;r^=bit;cols[bit.bit_length()-1]|=1<<z
        j=max(range(q),key=lambda j:cols[j].bit_count())
        def take_row(i):
            rr=list(rs);rr[i]=0
            sol=f(tuple(rr),cc-1,dd)
            return (sol[0]|1<<i,sol[1]) if sol is not None else None
        def take_col(j):
            rr=tuple(r&~(1<<j) for r in rs)
            sol=f(rr,cc,dd-1)
            return (sol[0],sol[1]|1<<j) if sol is not None else None
        if rs[i].bit_count()>dd:return take_row(i)
        if cols[j].bit_count()>cc:return take_col(j)
        # Pick edge in most-full row.
        j=max((z for z in range(q) if rs[i]>>z&1),key=lambda z:cols[z].bit_count())
        result=take_row(i)
        return result if result is not None else take_col(j)
    return f(adj,c,d)

def search(q,m,shape):
    a,b,c,d=shape
    A=[x for x in itertools.combinations(range(q),a) if sum(x)%q==0 and sum(v**3 for v in x)%q==0]
    B=[x for x in itertools.combinations(range(q),b) if sum(x)%q==0 and sum(v**3 for v in x)%q==0]
    ct=0
    for aa in A:
        for bb in B:
            ct+=1
            result=vc(masks(q,aa,bb,m),c,d,q)
            if result is not None:
                cc=[x for x in range(q) if result[0]>>x&1];dd=[x for x in range(q) if result[1]>>x&1]
                cc+=(list(x for x in range(q) if x not in cc))[:c-len(cc)]
                dd+=(list(x for x in range(q) if x not in dd))[:d-len(dd)]
                uncovered=[(x,y) for x in aa for y in bb if (x+y)%q not in cc and (x+m*y)%q not in dd]
                if uncovered:raise ValueError('invalid witness')
                return dict(q=q,m=m,shape=shape,checked=ct,filtered_total=len(A)*len(B),A=aa,B=bb,C=sorted(cc),D=sorted(dd),uncovered=uncovered)
    return dict(q=q,m=m,shape=shape,checked=ct,filtered_total=len(A)*len(B),no_witness=True)
def main():
    parser=argparse.ArgumentParser(); parser.add_argument('--out',required=True); args=parser.parse_args()
    r=[search(19,2,(4,11,8,5)),search(17,9,(4,11,7,6))]
    Path(args.out).write_text(json.dumps(r,indent=2)+'\n')
    print(json.dumps(r,indent=2))
if __name__=='__main__':main()
