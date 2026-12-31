"""Independent W94 H3 reviewer. Usage: python -BO h394.py PATH_TO_W94_SOURCE."""
import sys, json, math
from collections import Counter
from itertools import product
from pathlib import Path
sys.path.insert(0, str(Path(sys.argv[1]).resolve()))
import w94_issue4_falsification_suite as src
def require(ok, why):
    if not ok:
        raise ValueError(why)
def analyze(q, canonical):
    require(len(set(canonical)) == len(canonical), 'duplicate oracle input')
    mult = [sum((a*x+b*y-c)%q==0 for a,b,c in canonical)
            for x,y in product(range(q), repeat=2)]
    h=Counter(mult)
    d=Counter((a,b) for a,b,c in canonical)
    return dict(q=q, n=len(canonical), covered=q*q-h.get(0,0),
                directions=len(d), omitted=q+1-len(d), max_direction=max(d.values()),
                max_point=max(mult), histogram=dict(sorted(h.items())))
def build(q, base_shift, extend=False):
    qr={x*x%q for x in range(1,q)}
    nqr=set(range(1,q))-qr
    lines=[(1,0,c) for c in {0}|qr]+[(0,1,c) for c in {0}|qr]
    lines += [(1,-s%q,base_shift) for s in qr]
    if extend:
        lines += [(1,-s%q,1) for s in nqr-{q-1}]
    return lines
def order(base,p):
    return next(j for j in range(1,p) if pow(base,j,p)==1)
def main():
    cores=[analyze(q,build(q,0)) for q in (5,7,11,13,17,19,23,29,31,37,41,43)]
    for c in cores:
        q=c['q']; require(c['covered']==q*q and c['n']==(3*q+1)//2 and c['omitted']==(q-1)//2,'core mismatch')
        require(c['n']<=2*q-2 and c['max_direction']<q,'H3-b counterexample')
    literal65=analyze(43,build(43,1)); literal85=analyze(43,build(43,1,True)); true85=analyze(43,build(43,0,True))
    require(literal65['covered']==1618 and literal85['covered']==1838 and true85['covered']==1849,'literal/source mismatch')
    actual=src.run_selftest(); require(actual['status']=='PASS','source selftest fail')
    require({str(k):v for k,v in true85['histogram'].items()}==actual['q43_85_line_summary']['histogram'],'hist mismatch')
    invalid={}
    for q in (1,4,-2,0):
        try: invalid[str(q)]=src.check_simultaneous_realizability([(5,0)],q_req=q)
        except Exception as exc: invalid[str(q)]=type(exc).__name__
    require(all(invalid[str(q)]['status']=='PASS' for q in (1,4,-2)) and invalid['0']=='ZeroDivisionError','invalid q probes changed')
    q=2; p=23
    M=math.lcm(order(2,p),order(3,p))
    r=src.check_simultaneous_realizability([(p,0)],q_req=q,s_req=1)
    require((p-1)%q==0 and M%q!=0 and r['status']=='PASS','proper subgroup probe changed')
    # Ordinary CRT multiplier distinct prime targets remains feasible even when scalar joint powers incompatible.
    r_common=src.check_simultaneous_realizability([(7,0),(11,1)],'common')
    # m chosen for lines with (k,l)=(0,0) mod7, (1,1) mod11: -1 and -6^{-1}.
    residues=[(-1)%7,(-pow(6,-1,11))%11]
    multiplier=next(m for m in range(1,78) if m%7==residues[0] and m%11==residues[1])
    require(not r_common['realizable'] and multiplier==20 and (multiplier+1)%7==0 and (6*multiplier+1)%11==0,'CRT multiplier mismatch')
    # Exhaustive canonicalization of all nondegenerate triples at small q.
    affine_count=0
    for qsmall in (3,5,7,11):
        for a,b,c in product(range(qsmall),repeat=3):
            if a==b==0:
                continue
            A,B,C=src.canonicalize_affine_line(('ABC',a,b,c),qsmall)
            require((A==1 or (A==0 and B==1)) and
                    all(((a*x+b*y-c)%qsmall==0)==((A*x+B*y-C)%qsmall==0)
                        for x,y in product(range(qsmall),repeat=2)),'canonical oracle mismatch')
            affine_count+=1
    # Exhaustively verify scalar CRT contract for small primes and all target pairs.
    pair_count=0
    for p1,p2 in ((5,7),(5,11),(7,11),(7,13),(11,13),(11,17)):
        M1=math.lcm(order(2,p1),order(3,p1)); M2=math.lcm(order(2,p2),order(3,p2))
        joint=math.lcm(M1,M2)
        for a,b in product(range(M1),range(M2)):
            expected=any(z%M1==a and z%M2==b for z in range(joint))
            observed=src.check_simultaneous_realizability([(p1,a),(p2,b)],'common')['realizable']
            require(expected==observed,'scalar CRT oracle mismatch'); pair_count+=1
    print(json.dumps(dict(status='PASS',affine_count=affine_count,scalar_crt_pairs=pair_count,source_selftest=actual['checks'],cores=cores,literal65=literal65,literal85=literal85,true85=true85,invalid_q=invalid,proper_subgroup={'p':p,'q':q,'M':M,'p_minus_1':p-1,'source':r},independent_multiplier_example=multiplier),sort_keys=True,indent=2))
if __name__=='__main__':
    main()
