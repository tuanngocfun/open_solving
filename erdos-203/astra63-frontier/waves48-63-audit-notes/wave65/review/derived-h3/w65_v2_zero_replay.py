"""Complete active-slot coefficient recurrence for the ten scoped F_q cases with v2=0.
Only trivial normalized monomials survive; this is not a global cover exclusion.
"""
from w64_w6_survivor_replay import CASES, lin, mat, rhs

def main():
    for idx,t,q,m in CASES:
        a,b,c,d=t
        first=mat(t,1,m,q)
        det=(first[0][2]*first[1][3]-first[0][3]*first[1][2])%q
        if not (a%q and b%q and det):
            raise RuntimeError(f"translation normalization precondition failed: {idx,t,q,m}")
        states = [{0:(1,)*4, 2:(0,)*4}]
        counts = []
        for w in range(3,max(t)+1):
            act=[i for i in range(4) if t[i]>=w]
            states=[{**st,w:v} for st in states for v in lin(mat(t,w,m,q),rhs(t,w,m,q,st),q,act)]
            counts.append(len(states))
            if len(states)>100000:
                raise RuntimeError(f"state cap exceeded: {idx,t,q,m,w}")
        if len(states)!=1 or any(any(v) for w,v in states[0].items() if w>0):
            raise RuntimeError(f"nontrivial state survived: {idx,t,q,m}")
        print(idx,t,q,m,counts,"nontrivial 0", "M1_cd_det", det)

if __name__=="__main__":
    main()
