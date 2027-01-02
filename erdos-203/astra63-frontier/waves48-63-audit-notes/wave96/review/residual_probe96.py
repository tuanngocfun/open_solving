"""Independent exact small-order/AP checks and factor recheck of existing W92 receipts."""
import sys, json, math
from pathlib import Path
from fractions import Fraction
from functools import lru_cache
sys.path.insert(0,sys.argv[1])
import w96_residual_order_peer as peer
import w96_fresh_verifier as fresh

def check(x,why):
    if not x: raise RuntimeError(why)
@lru_cache(None)
def factors(h):
    out={}; p=2
    while p*p<=h:
        while h%p==0:
            out[p]=out.get(p,0)+1; h//=p
        p+=1
    if h>1:out[h]=1
    return out
@lru_cache(None)
def order(p):
    if p in (2,3):return None
    a,b=2%p,3%p; d=1
    while (a,b)!=(1,1):
        a,b=a*2%p,b*3%p;d+=1
    return d
n=positive=0
for h in range(2,2001):
    actual={order(p) for p in factors(h)}
    for d in range(1,65):
        want=actual=={d};got=peer.check_exact_order_support(h,d,d)[0]=='PASS'
        check(want==got,('support',h,d,want,got));n+=1;positive+=want
print('joint-order oracle',n,'positive',positive)
n=positive=0
for h in range(2,1201):
    pfs=factors(h);ds={order(p) for p in pfs}
    if len(ds)!=1 or None in ds:continue
    d=next(iter(ds));step=math.lcm(d,2)
    for cutoff in (3,5,7,11,29,37,97):
        first=cutoff+1+(1-(cutoff+1))%step;prod=1
        for c in range(5):
            if c:
                want=min(pfs)>cutoff and prod<=h<prod*(first+c*step)
                result=peer.verify_residual_row(d,h,[{'H':h,'d':d,'c':c,'first':first,'step':step}],cutoff,require_canonical_bracket=True)
                check((result['status']=='PASS')==want,('AP/cutoff',h,d,c,cutoff,result,want))
                if want:check(c>=len(pfs),('count',h,c))
                n+=1;positive+=want
            prod*=first+c*step
print('canonical AP oracle',n,'positive',positive)
p=Path(sys.argv[2]); doc=json.loads(p.read_text()); total_n=0
for row in doc['rows']:
    q,k,L=row['q'],row['k'],row['L'];tail=Fraction(0)
    for b in row['bins']:
        h=int(b['bin_hex'],16);d=b['d'];c=b['c'];pfs=factors(h)
        check(all(p>22000000 for p in pfs),'cutoff')
        ds=sorted({t for i in range(1,math.isqrt(L)+1) if L%i==0 for t in (i,L//i)})
        for prime in pfs:
            check(next(t for t in ds if pow(2,t,prime)==pow(3,t,prime)==1)==d,'order')
        check(c>=len(pfs),'count');tail+=Fraction(c,d)*(Fraction(q,q-k) if d%q==0 else 1);total_n+=1
        print('real bin',L,h,d,c,pfs)
    check(tail==Fraction(row['tail']),'tail')
print('verified actual bins by factorization',total_n)
r=peer.verify_direction_bundle_bins(str(p.parent)); print('bundle',r);check(r['status']=='PASS' and r['case_count']==8 and r['total_residual_bins']==6,'bundle')
print('fresh selftest',fresh.run_selftest());check(fresh.run_selftest()['all_passed'],'fresh')
for G,known,br in [(1,[],'0'),(5,[(5,4,1)],'1/4'),(455,[(5,4,1),(7,6,1),(13,12,1)],'1/2')]:
    result=fresh.verify_unconditional_bound_certified(12,G,known,[],5,br);print('fresh',G,result);check(result['passed']==(G==455),'fresh GCD')
print('independent scoped residual/order results complete')
# Previous W95 mismatches now rejected by standalone CLI, not merely core API.
import subprocess,tempfile
with tempfile.TemporaryDirectory() as td:
    f=Path(td,'direction.json')
    for name,row,wanted in [
       ('R1_wrong_tail',{'L':12,'residual_hex':'0x1','bins':[],'q':2,'k':1,'tail':'99'},False),
       ('invalid_k',{**doc['rows'][0],'q':2,'k':3,'tail':'-1/127400'},False),
       ('scope_no_tail',{'L':12,'residual_hex':'0x1','bins':[],'q':2,'k':1},True),
       ('scope_no_direction',{'L':12,'residual_hex':'0x1','bins':[],'tail':'0'},True),
       ]:
        f.write_text(json.dumps({'rows':[row]}))
        proc=subprocess.run([sys.executable,'-BO',str(Path(sys.argv[1],'w96_residual_order_peer.py')),'--verify-bundle',td],capture_output=True,text=True)
        print(name,proc.returncode,json.loads(proc.stdout)['status']);check((proc.returncode==0)==wanted,name)
