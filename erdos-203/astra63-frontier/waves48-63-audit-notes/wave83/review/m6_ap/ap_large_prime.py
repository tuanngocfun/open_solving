"""Independent signed-label reduction for q>=23; replay selected primes."""
from itertools import combinations, product
from math import comb
import json
from pathlib import Path
from ap_alternate import add,solve
def solve_signed(q,k,new):
    A=B=tuple(range(-5,6))
    C=tuple(sorted(set(range(k-9,10-k))|{z for f,z in new if f=='C'}))
    D=tuple(sorted(set(range(-k,k+1))|{z for f,z in new if f=='D'}))
    labels=[(f,z) for f,S in [('A',A),('B',B),('C',C),('D',D)] for z in S]
    idx={z:i for i,z in enumerate(labels)}
    rows=[]
    for a,b in product(A,B):
        options=[]
        for f,S,s,sign in [('C',C,a+b,1),('D',D,a-b,-1)]:
            if s in S:
                v=[0]*len(labels);v[idx['A',a]]=1;v[idx['B',b]]=sign%q;v[idx[f,s]]=q-1
                options.append((tuple(v),0,(-b)%q if f=='D' else 0))
        if not options:raise ValueError('base must cover')
        rows.append(options)
    basis={};allowed={1}
    for opts in rows:
        if len(opts)==1:
            basis,allowed=add(q,basis,allowed,opts[0])
            if not allowed:return False,False
    return bool(allowed),bool(solve(q,basis,allowed,[r for r in rows if len(r)>1]))

def main():
    out=[]
    for q in (23,29,31,37,41,101):
        for k in range(1,5):
            extras=[(f,z) for f,S in [('C',set(range(k-9,10-k))),('D',set(range(-k,k+1)))] for z in range(-10,11) if z not in S]
            if len(extras)!=22:raise ValueError('active label count')
            inactive=2*(q-21)
            feasible=[];necessary=[]
            for s in range(3):
                sat=[];nec=0
                for labels in combinations(extras,s):
                    n,y=solve_signed(q,k,labels)
                    if n:nec+=1
                    if y:sat.append(labels)
                feasible.append(sat);necessary.append(nec)
            row=dict(q=q,k=k,active_labels=len(extras),inactive_labels=inactive,necessary_by_active=necessary,sat_by_active=feasible)
            for s in (1,2):
                row[f'full_configs{s}']=(q-1)*sum(comb(22,j)*comb(inactive,s-j) for j in range(s+1))
                row[f'full_necessary{s}']=(q-1)*sum(necessary[j]*comb(inactive,s-j) for j in range(s+1))
                row[f'full_covers{s}']=(q-1)*sum(len(feasible[j])*comb(inactive,s-j) for j in range(s+1))
            print(json.dumps(row),flush=True);out.append(row)
    Path(__file__).with_name('ap_large_prime.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
