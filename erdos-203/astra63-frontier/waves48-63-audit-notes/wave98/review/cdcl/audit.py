"""Independent bounded Boolean proof-receipt audit. Usage: python -B audit.py /path/to/w98."""
import sys,random,itertools,json,hashlib,collections
from pathlib import Path
sys.path.insert(0,sys.argv[1])
from w98_cdcl_rup_solver import solve_cnf_with_rup
from w98_rup_lrat_checker import verify_rup_proof
def require(ok, msg):
    if not ok: raise ValueError(msg)
def oracle(n,fs):
    return any(all(any(row[abs(l)-1]==(l>0) for l in c) for c in fs) for row in itertools.product((False,True),repeat=n))
def check(n,fs,proof):
    active={i:set(c) for i,c in enumerate(fs,1)}
    last=len(fs); steps=0; empty=False
    for line in proof.splitlines():
        require(not empty,'after empty')
        parts=list(map(int,line.split())); cid=parts[0]
        require(cid>last,'non increasing id')
        i=parts.index(0,1); c=set(parts[1:i]); hs=parts[i+1:-1]
        require(parts[-1]==0 and hs and all(h in active for h in hs),'bad hint')
        require(all(0<abs(l)<=n and -l not in c for l in c),'invalid clause')
        assigned={-l for l in c}
        for pos,h in enumerate(hs):
            cl=active[h]
            require(not(cl & assigned),'satisfied hint')
            rem=cl-{ -l for l in assigned }
            require(len(rem)<=1,'nonunit hint')
            if len(rem)==0:
                require(pos==len(hs)-1,'trailing hints')
                break
            assigned |= rem
        else: raise ValueError('no conflict')
        active[cid]=c; last=cid; steps+=1; empty=not c
    require(empty,'no empty clause'); return steps
def suite():
    for n in range(3):
        cs=[tuple(i*s for i,s in enumerate(v,1) if s) for v in itertools.product((-1,0,1), repeat=n)]
        for mask in range(1<<len(cs)):
            yield 'exhaustive',n,[c for i,c in enumerate(cs) if mask>>i&1]
    for perm in itertools.permutations([(1,),(-1,),(2,),(-2,)]):
        yield 'root_units',2,list(perm)
        for j in range(5):
            yield 'empty_position',2,list(perm[:j])+[()]+list(perm[j:])
    rng=random.Random(472098)
    for n in (3,4,5,6,7):
        for j in range(1200):
            fs=[]
            for _ in range(rng.randint(1,n*8)):
                k=rng.choice((0,1,2,2,3,3,3,4)) if j%4==0 else rng.choice((2,3,3,3,4))
                fs.append(tuple(rng.choice((-1,1))*rng.randint(1,n) for a in range(k)))
            yield 'seeded',n,fs
    for n in (3,4,5,6,7):
        for j in range(80):
            fs=[tuple((i+1)*s for i,s in enumerate(row)) for row in itertools.product((-1,1),repeat=n)]
            rng.shuffle(fs)
            if j%2==0: fs.pop()
            yield 'full_cube',n,fs
def main():
    counts=collections.Counter(); err=[]; proof_steps=0; max_steps=0
    for k,n,fs in suite():
        counts[k]+=1; sat=oracle(n,fs); counts['SAT' if sat else 'UNSAT']+=1
        try:
            r=solve_cnf_with_rup(n,fs,10000)
            require(r['result']==('SAT' if sat else 'UNSAT'),'classification')
            if sat:
                require(all(any(r['model'][abs(l)]==(l>0) for l in c) for c in fs),'model')
            else:
                proof=r['proof_text']
                steps=check(n,fs,proof); proof_steps+=steps; max_steps=max(max_steps,steps)
                require(r['proof_steps']==steps,'step count')
                require(r['proof_sha256']==hashlib.sha256(proof.encode()).hexdigest(),'hash')
                dimacs=f'p cnf {n} {len(fs)}\n'+'\n'.join(' '.join(map(str,c))+' 0' for c in fs)+'\n'
                require(verify_rup_proof(dimacs,proof)['status']=='PASS','stock checker rejection')
        except Exception as e:
            counts['errors']+=1
            if len(err)<5: err.append(dict(n=n,clauses=fs,error=repr(e),result=r if 'r' in locals() else None))
    out=dict(status='PASS' if not err else 'HOLD',counts=dict(counts),proof_steps=proof_steps,max_steps=max_steps,errors=err)
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
