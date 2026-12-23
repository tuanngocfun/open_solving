#!/usr/bin/env python3
"""Check homogeneous polynomial criterion vs exact coverage for q=2,3,5 N<=9; finite empirical only."""
from h_test import *
def allcounts(q,total,prefix=()):
    if len(prefix)==q:
        yield prefix+(total,);return
    for j in range(total+1):yield from allcounts(q,total-j,prefix+(j,))
def main():
    out=[]
    for q in (2,3,5):
        cases=checked=counter=nodes=0
        for N in range(10):
            for c in allcounts(q,N):
                cases+=1
                C=h_coeff(q,c)
                possible,ans,n=exact_cover(q,c)
                checked+=1;nodes+=n
                if (C is None)!=possible:
                    counter+=1
                    print("counterexample",q,N,c,"cert",C,"possible",possible,flush=True)
        print(dict(q=q,max_n=9,histograms=cases,checked=checked,disagreements=counter,search_nodes=nodes),flush=True)
if __name__=='__main__':main()
