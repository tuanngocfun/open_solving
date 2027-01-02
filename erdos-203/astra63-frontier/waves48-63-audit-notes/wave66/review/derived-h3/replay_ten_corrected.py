"""Recheck the ten previous W64 W6..W12 scoped cases with corrected reciprocal
A/B moments (all raw v2 vectors including zero). Any cap is explicitly OPEN.
At max directional size, recover the four root sets and directly check A×B.
"""
import corrected_moment_recurrence as solver
import verify_active_slot_counterexample as mathcore
CASES=[(4,(4,11,7,6),13,2),(19,(7,11,9,7),17,9),
       (25,(8,11,10,7),17,9),(25,(8,11,10,7),19,10),
       (31,(9,11,11,7),19,10),(33,(9,11,9,9),19,2),
       (33,(9,11,9,9),19,10),(40,(10,11,10,9),19,10),
       (48,(11,11,10,10),13,3),(48,(11,11,10,10),13,9)]
CAP=500000

def run(t,q,m):
    for mod in (solver,mathcore):
        mod.T=t;mod.Q=q;mod.M=m
    mat=mathcore.matrix(1)
    det=(mat[0][2]*mat[1][3]-mat[0][3]*mat[1][2])%q
    mathcore.need(t[0]%q and t[1]%q and det,
                  f"translation normalization precondition failed {t,q,m}")
    mathcore.need(max(t)<=q and t[2]<q and t[3]<q,
                  f"nontrivial geometry precondition failed {t,q,m}")
    base={0:(1,)*4,1:(0,)*4}
    states=[{**base,2:v} for v in solver.candidates(base,2)]
    hist=[len(states)]
    for w in range(3,max(t)+1):
        new=[]
        for s in states:
            for v in solver.candidates(s,w):
                new.append({**s,w:v})
                if len(new)>CAP:
                    return "CAP",w,hist,0,0,None
        states=new
        hist.append(len(states))
    split=0; covers=0; example=None; cover_set=set()
    for s in states:
        sets=solver.to_sets(s)
        if not sets:
            continue
        split+=1
        A,B,C,D=sets
        if all((x+y)%q in C or (x+m*y)%q in D for x in A for y in B):
            covers+=1
            canonical=tuple(tuple(sorted(x)) for x in sets)
            cover_set.add(canonical)
            if example is None:
                example=canonical
    if (t,q,m)==((4,11,7,6),13,2):
        orbit={tuple(tuple(sorted({r*s%q for r in vals})) for vals in mathcore.SETS)
               for s in range(1,q)}
        mathcore.need(cover_set==orbit,"unexpected O1 scaling orbit")
        print("Row4 all six exact covers are the dilation orbit of archived O1 witness",flush=True)
    return "COMPLETE_NORMALIZED",max(t),hist,split,covers,example

def main():
    for idx,t,q,m in CASES:
        mat=mathcore
        status,w,hist,split,covers,example=run(t,q,m)
        print(idx,t,q,m,status,w,"states",hist,
              "split",split,"covers",covers,"example",example,flush=True)

if __name__=="__main__":
    main()
