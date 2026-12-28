"""Corrected exact local recurrence: complete-homogeneous A/B moments are
infinite; after the size cutoff they are determined, not zero. Enumerate ALL
raw v2 values, and impose distinct split offset sets on complete candidate
states. Scope of included example only: normalized h1=0, q13,m2,(4,11,7,6).
"""
from itertools import product
from verify_active_slot_counterexample import Q, M, T, SETS, matrix, rhs, need, fits


def reciprocal(seq,n):
    """Inverse series 1/seq, constant coefficient 1."""
    p=[1]
    for j in range(1,n+1):
        p.append(-sum(seq[i]*p[j-i] for i in range(1,j+1))%Q)
    return p


def forced_AB(state,w,i):
    n=T[i]
    moments=[state.get(k,(0,)*4)[i] for k in range(w)]
    inv=reciprocal(moments,n)
    return -sum(inv[j]*moments[w-j] for j in range(1,n+1))%Q


def solve_rows(mat,right,active,fixed):
    """Exact Gaussian elimination, padding all four slots with fixed values."""
    A=[[row[j]%Q for j in active]+[(r-sum(row[j]*v for j,v in fixed.items()))%Q]
       for row,r in zip(mat,right)]
    pivots=[]
    n=len(active)
    row=0
    for j in range(n):
        k=next((k for k in range(row,len(A)) if A[k][j]),None)
        if k is None:
            continue
        A[row],A[k]=A[k],A[row]
        u=pow(A[row][j],-1,Q)
        A[row]=[x*u%Q for x in A[row]]
        for r in range(len(A)):
            if r!=row:
                u=A[r][j]
                A[r]=[(x-u*y)%Q for x,y in zip(A[r],A[row])]
        pivots.append(j)
        row+=1
    if any(not any(r[:n]) and r[n] for r in A):
        return
    free=[j for j in range(n) if j not in pivots]
    for f in product(range(Q),repeat=len(free)):
        x=[0]*n
        for j,v in zip(free,f):
            x[j]=v
        for i,j in enumerate(pivots):
            x[j]=(A[i][n]-sum(A[i][k]*x[k] for k in free))%Q
        v=[fixed.get(i,0) for i in range(4)]
        for j,u in zip(active,x):
            v[j]=u
        need(fits(mat,v,right),"solver residual")
        yield tuple(v)


def candidates(state,w):
    active=[i for i in range(4) if T[i]>=w]
    fixed={i:(forced_AB(state,w,i) if i in (0,1) else 0)
           for i in range(4) if i not in active}
    return solve_rows(matrix(w),rhs(state,w),active,fixed)


def to_sets(state):
    poly=[]
    for i,n in enumerate(T):
        seq=[state.get(k,(0,)*4)[i] for k in range(n+1)]
        p=reciprocal(seq,n) if i<2 else seq
        roots={r for r in range(Q) if sum(p[j]*pow(r,n-j,Q) for j in range(n+1))%Q==0}
        if len(roots)!=n:
            return None
        poly.append(roots)
    return tuple(poly)


def main():
    state0={0:(1,)*4,1:(0,)*4}
    states=[{**state0,2:v} for v in candidates(state0,2) if any(v)]
    print("raw nonzero v2 seeds",len(states))
    for w in range(3,16):
        states=[{**s,w:v} for s in states for v in candidates(s,w)]
        need(len(states)<=500000,"independent bound exceeded")
        print("weight",w,"states",len(states))
    covers=[]
    for s in states:
        sets=to_sets(s)
        if sets is None:
            continue
        A,B,C,D=sets
        if all((x+y)%Q in C or (x+M*y)%Q in D for x in A for y in B):
            covers.append(sets)
    need(SETS in covers,"archived explicit cover lost")
    print("distinct split geometric covers",len(covers),"archived O1 witness retained")
    print("PASS: corrected moment recurrence retains the known geometric cover")


if __name__=="__main__":
    main()
