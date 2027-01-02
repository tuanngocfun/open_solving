"""Independent finite-field line arithmetic and exact geometry checks."""
import collections
import math
import json

def req(cond,msg):
    if not cond:
        raise ValueError(msg)

def prime(n):
    return n>=2 and all(n%d for d in range(2,math.isqrt(n)+1))

def formula_hist(q,R,N,omit):
    # Build joint character-class counts, x=0 and x=1 explicit.
    # For y nonzero, its square class determines multiplicity.
    # Exactly one y=(x-1)/omit is lost when (x-1)!=0.
    h=collections.Counter()
    r=len(R)
    for x in range(q):
        ix=int(x in R or x==0)
        if x==0: h[ix+1+r]+=1
        elif x==1: h[ix+1+r-1]+=1
        else: h[ix+1]+=1
        for Y in [R,N]:
            # core diag iff x!=0 and chi(x)=chi(y)
            diag=int(x in Y)
            hor=int(Y is R)
            z=(x-1)%q
            diag2=int(z in (N if Y is R else R))
            base=ix+hor+diag+diag2
            h[base]+=r-diag2
            if diag2: h[base-1]+=1
    return dict(sorted((k,v) for k,v in h.items() if v))

def point_counts(q, family, literal=False):
    R={i*i%q for i in range(1,q)}
    N=set(range(1,q))-R
    axis=R|{0}
    counts=[0]*(q*q)
    for c in axis:
        for p in range(q):
            counts[c*q+p]+=1
            counts[p*q+c]+=1
    offset=int(literal)
    for s in R:
        for y in range(q):
            counts[((s*y+offset)%q)*q+y]+=1
    if family=='full':
        for s in N:
            for y in range(q):
                counts[((s*y+1)%q)*q+y]+=1
    return counts,R,N

def hist(a):
    return dict(sorted(collections.Counter(a).items()))

def miss(a,q):
    return {(k//q,k%q) for k,v in enumerate(a) if not v}

def test():
    p_count=0
    omissions=0
    point_total=0
    q43={}
    for q in range(3,128):
        if not prime(q): continue
        p_count+=1
        corrected,R,N=point_counts(q,'core')
        literal,_,_=point_counts(q,'core',True)
        req(not miss(corrected,q),'core')
        expected={(x,y) for x in N for y in N if (x-1)%q in R}
        req(miss(literal,q)==expected,'literal region')
        A=(q-(1 if q%4==1 else -1))//4
        req(len(expected)==A*len(N),'formula')
        req(sum(corrected)==q*(3*q+1)//2,'count')
        if q>=5: req(max(corrected)<q,'core pencil')
        full,_,_=point_counts(q,'full')
        litfull,_,_=point_counts(q,'full',True)
        h0=None
        for omit in sorted(N):
            omissions+=1
            ext=full[:]; lext=litfull[:]
            for y in range(q):
                k=((omit*y+1)%q)*q+y
                ext[k]-=1; lext[k]-=1
            req(not miss(ext,q),'extension')
            req(sum(ext)==q*(2*q-1),'extension count')
            if q>=5: req(max(ext)<q,'extension pencil')
            expected_lext={(x,y) for x,y in expected if (x-omit*y-1)%q==0}
            req(miss(lext,q)==expected_lext and len(expected_lext)==A,'literal extension')
            h=hist(ext)
            req(h==formula_hist(q,R,N,omit),'analytical histogram')
            req(h0 is None or h0==h,'omission invariance')
            h0=h
            point_total+=2*q*q
            if q==43 and omit==42:
                q43={'core_hist':hist(corrected),'extension_hist':h,'literal_core_misses':len(expected),'literal_extension_misses':sorted(expected_lext)}
        point_total+=2*q*q
    # W96's listed arithmetic witnesses, independently checked.
    residues=[t for t in range(77) if (t+1)%7==0 and (6*t+1)%11==0]
    req(residues==[20],'CRT')
    exps=[(a,b) for a in range(30) for b in range(30) if (20*pow(2,a,77)*pow(3,b,77)+1)%77==0]
    req((1,16) in exps and len(exps)==15,'common exponent')
    req(not any(t%6==0 and t%10==1 for t in range(30)),'scalar CRT')
    ords=[next(k for k in range(1,23) if pow(b,k,23)==1) for b in (2,3)]
    req(ords==[11,11],'orders')
    req(prime(11240807) and 11240806%29**2==0 and 11240806%29**3!=0,'valuation')
    print(json.dumps({'prime_count':p_count,'all_omitted_slope_cases':omissions,'point_incidence_histogram_entries_checked':point_total,'q43':q43,'scalar_crt_no_solution':True,'common_exponent_solutions_mod30_pair_grid':len(exps),'p23_orders':ords,'valuation_29':2,'status':'SCOPED_PASS'},indent=2))
if __name__=='__main__': test()
