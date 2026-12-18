"""Proof replay: cube hybrids with unrestricted indices need 3,101 primes."""
from frontier_base import orbit_reps, safe_cells, tails_for, fl
from verify144 import caps, max_splits, S
from tail144 import exact_tail

def main():
    t,order,power=exact_tail(fl,40000)
    assert power==7
    assert t[(1,1)].numerator==1 and t[(1,1)].denominator==18000 and order[(1,1)]==40145
    far=tails_for(t)
    results={3100:[],3101:[]}
    for rep in orbit_reps(True):
        safe=safe_cells(True,rep)
        W=caps(True,rep,[1]*len(safe),3101,far)
        for N in results:
            charge,split=max_splits(W,N)
            results[N].append((charge,rep,split))
        print("orbit",rep,"safe cells",len(safe),"charge at 3100",results[3100][-1][0])
    assert len(results[3100])==16
    best=max(results[3100]); next_=max(results[3101])
    assert best==(999976173618741118,(0,0,9,0,0),(24,98,2978)) and best[0]<S*S
    assert next_==(1000058987618741118,(0,0,9,0,0),(24,98,2979))
    print("MAX 3100",best)
    print("NEXT 3101",next_,"(majorant only)")
if __name__=='__main__':
    main()
