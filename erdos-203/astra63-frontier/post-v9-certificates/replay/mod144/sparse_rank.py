"""Verify exact ranks after checking only the expensive off-table orders."""
import sys
from fractions import Fraction as F
import frontier_base as f
from noncube_lift import lifted, prior
from sparse_tail import sparse_data
from verify144 import caps,max_splits,S

def main():
    ratio=F(sys.argv[1]) if len(sys.argv)>1 else F(9,10)
    far,extra,orders=sparse_data(f,ratio)
    bank=prior()
    print("ratio",ratio,"exception orders",orders,"genuine primes",len(extra),flush=True)
    for cube in (True,False):
        summaries=[]
        for rep in f.orbit_reps(cube):
            w=([1]*len(f.safe_cells(True,rep))) if cube else lifted(bank,rep)
            W=caps(cube,rep,w,4500,far,extra)
            lo=0;hi=4500
            assert max_splits(W,hi)[0]>=S*S
            while hi-lo>1:
                mid=(hi+lo)//2
                if max_splits(W,mid)[0]<S*S:lo=mid
                else:hi=mid
            summaries.append((lo,rep,W))
        N=min(z[0] for z in summaries)
        best=max((max_splits(W,N),rep) for _,rep,W in summaries)
        nxt=max((max_splits(W,N+1),rep) for _,rep,W in summaries)
        assert best[0][0]<S*S<=nxt[0][0]
        if ratio==F(9,10):
            expected = (3289,999956527476344708,1000031060476344708) if cube else (1653,999943893618623122,1000049790618623122)
            assert (N,best[0][0],nxt[0][0])==expected
        print("cube" if cube else "noncube",len(summaries),"minimum",N+1,
              "best",best,"next budget (majorant only)",nxt,flush=True)
if __name__=='__main__':
    main()
