"""Refine quotient union by conditional independent pivot with d=1."""
from independent import *
from pathlib import Path
def project_pivot(rem,m=60,pivot=23):
    P=lcm(*rem.values());ep=rem[pivot];require(gcd(ep,m)==1,'pivot not constant')
    centers=[5,7,11,13];cf=[];groups={};scale=P*ep
    for p,e in sorted(rem.items()):
        if p==pivot:continue
        d=gcd(e,m);a,b=subgroup_logs(p,e);ff=masks(a,b,d,m)
        if p in centers:require(d==e,'center not exact');cf.append(ff+(0,))
        else:
            # On every quotient fiber pivot is independent of all leaf events whose
            # tail orders are coprime to ep, including their full union.
            tail=e//d;w=d*(P//e)*(ep-1 if gcd(tail,ep)==1 else ep)
            groups[ff]=groups.get(ff,0)+w
    full=(1<<(m*m))-1;best=0;states=0
    for fs in product(*cf):
        u=fs[0]|fs[1]|fs[2]|fs[3];r=full^u
        val=u.bit_count()*scale+r.bit_count()*P+sum(max((r&f).bit_count() for f in ff)*w for ff,w in groups.items())
        best=max(best,val);states+=1
    return dict(m=m,pivot=pivot,states=states,upper=str(Fraction(best,m*m*scale)),margin=str(1-Fraction(best,m*m*scale)),strict=best<m*m*scale)
if __name__=='__main__':
    reports=[]
    for cap,f in [(1100,'../k_order/exact_joint_order.json'),(2000,'ledger_2000.json')]:
        rows=[tuple(x) for x in json.load(open(f))['support'] if x[1]<=cap];rem,_=peel(rows)
        r=project_pivot(rem);r['cap']=cap;r['residual']=len(rem);reports.append(r)
        print(r,flush=True);Path('pivot.json').write_text(json.dumps(reports,indent=2)+'\n')
