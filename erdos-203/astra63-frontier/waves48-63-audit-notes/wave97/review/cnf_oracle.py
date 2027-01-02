#!/usr/bin/env python3
"""Independent finite CNF oracle; compare arithmetic and set-cover masks."""
import itertools, math, random, sys, json
sys.path.insert(0,sys.argv[1])
import w97_canonical_cnf_builder as subj

def need(ok,msg):
    if not ok:
        raise ValueError(msg)

def factor(n):
    out=[]; d=2
    while d*d<=n:
        if n%d==0:
            out.append(d)
            while n%d==0:n//=d
        d+=1
    if n>1:out.append(n)
    return out

def candidates(L):
    g=math.gcd(2**L-1,3**L-1)
    return g,factor(g)

def required(p,a,b):
    # No modular inverse in oracle. Walk all nonzero residues to solve equation.
    return next(r for r in range(1,p) if (1+r*pow(2,a,p)*pow(3,b,p))%p==0)

def oracle(L,points):
    g,ps=candidates(L)
    req=[[required(p,a,b) for p in ps] for a,b in points]
    opts={p:sorted({row[j] for row in req}) for j,p in enumerate(ps)}
    v=[(p,r) for p in ps for r in opts[p]]
    pos=[[v.index((p,row[j]))+1 for j,p in enumerate(ps)] for row in req]
    neg=[[-v.index((p,r))+(-1),-v.index((p,s))+(-1)] for p in ps for r,s in itertools.combinations(opts[p],2)]
    return ps,req,v,pos,neg

def reachable(L,points):
    ps,req,v,pos,neg=oracle(L,points)
    opts=[]
    for j,p in enumerate(ps):
        masks={0:0}
        for i,row in enumerate(req):masks[row[j]]=masks.get(row[j],0)|(1<<i)
        opts.append(masks)
    states={0:()}
    for m in opts:
        states={x|y:rs+(r,) for x,rs in states.items() for r,y in m.items()}
    allmask=(1<<len(points))-1
    return ps,states,opts,states.get(allmask)

def check_cnf(L,S):
    ps,req,vs,pos,neg=oracle(L,S)
    a=subj.build_canonical_cnf(L,S,method='A'); b=subj.build_canonical_cnf(L,S,method='B')
    for z in (a,b):
        need(z['primes']==ps and z['var_list']==vs and z['pos_clauses']==pos and z['amo_clauses']==neg,'canonical mapping mismatch')
    need(a['dimacs']==b['dimacs'],'A/B mismatch')
    return len(a['clauses'])

def brute(L,S):
    G,ps=candidates(L); a=subj.build_canonical_cnf(L,S)
    count=0
    for m in range(G):
        ar=all(any((m*pow(2,x,p)*pow(3,y,p)+1)%p==0 for p in ps) for x,y in S)
        vals={i:(m%p==r) for (p,r),i in a['var_map'].items()}
        sat=all(any(vals[abs(lit)]==(lit>0) for lit in cl) for cl in a['clauses'])
        need(ar==sat,'direct CNF mismatch')
        count+=ar
    return count,G

def main():
    rng=random.Random(970203); ncnf=0; clause_count=0; nclasses=0; nb=0
    details={}
    for L in (6,12,24,36,48):
        core=subj.VERIFIED_MINIMAL_UNSAT_CORES[L]
        for i in range(25):
            n=rng.randint(1,min(L*L,12))
            S=sorted(rng.sample(list(itertools.product(range(L),repeat=2)),n))
            clause_count+=check_cnf(L,S); ncnf+=1
            if L<=12:
                x,g=brute(L,S); nclasses+=g; nb+=1
        clause_count+=check_cnf(L,core);ncnf+=1
        ps,states,opts,x=reachable(L,core)
        need(x is None,'core incorrectly SAT')
        meets=[]; witnesses=[]
        for i in range(len(core)):
            S=core[:i]+core[i+1:]
            ps2,ss,oo,rs=reachable(L,S)
            need(rs is not None,'core not inclusion-minimal')
            # CRT independently by summation, then direct check of all remaining points.
            G=math.prod(ps2)
            m=sum(r*(G//p)*pow(G//p,-1,p) for p,r in zip(ps2,rs))%G
            need(all(any((m*pow(2,a,p)*pow(3,b,p)+1)%p==0 for p in ps2) for a,b in S),'CRT failed')
            ok,_,got=subj.verify_sat_witness_crt(L,S,ps2,dict(zip(ps2,rs)))
            need(ok and got==m,'subject CRT mismatch')
            meets.append(len(ss));witnesses.append(m)
        cap=[max(mask.bit_count() for mask in o.values()) for o in opts]
        details[L]={'G':candidates(L)[0],'primes':ps,'size':len(core),'capacity_per_prime':cap,'max_covered':max(x.bit_count() for x in states),'reachable_union_masks':len(states),'deletion_witnesses':witnesses}
        if L==36:
            maxopts=[[r for r,mask in o.items() if mask.bit_count()==h] for o,h in zip(opts,cap)]
            forced=[(i,j) for i,j in itertools.combinations(range(len(ps)),2) if all(opts[i][r]&opts[j][s] for r,s in itertools.product(maxopts[i],maxopts[j]))]
            details[L]['capacity_sum']=sum(cap);details[L]['maximal_options']=maxopts
            details[L]['forced_overlap_primes']=[[ps[i],ps[j]] for i,j in forced]
            need(sum(cap)==len(core) and (0,1) in forced,'noncapacity proof fails')
    print(json.dumps({'status':'PASS','canonical_differential_cases':ncnf,'clauses_compared_each_builder':clause_count,'full_m_class_checks':nclasses,'full_m_case_sets':nb,'cores':details},sort_keys=True,indent=2))
if __name__=='__main__': main()
