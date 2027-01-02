"""W95 audit: run python -BO residual95.py W95_SOURCE W92_DIRECTION."""
import sys, json, math, tempfile, subprocess
from pathlib import Path
from fractions import Fraction
from functools import lru_cache
sys.path.insert(0,sys.argv[1])
import w95_residual_order_peer as peer
import w95_fresh_verifier as fresh
direction=Path(sys.argv[2])
def check(x,why):
    if not x: raise RuntimeError(why)
def factors(h):
    out={}
    p=2
    while p*p<=h:
        while h%p==0:
            out[p]=out.get(p,0)+1
            h//=p
        p+=1
    if h>1: out[h]=1
    return out
@lru_cache(None)
def order(p):
    if p in (2,3):return None
    a,b=2%p,3%p
    d=1
    while (a,b)!=(1,1):
        a,b=a*2%p,b*3%p
        d+=1
    return d
n=positive=comp=0
for H in range(2,1601):
    pfs=factors(H)
    actual={order(p) for p in pfs}
    for d in range(1,49):
        want=actual=={d}
        got=peer.check_exact_order_support(H,d,d)[0]=='PASS'
        check(want==got,('support',H,d,want,got))
        n+=1
        positive+=want
        comp+=want and (len(pfs)>1 or sum(pfs.values())>1)
print('exact support oracle',n,'positive',positive,'composite/power',comp)
# independent cutoff and AP capacity tests with true prime factors
n=positive=0
for H in range(2,1000):
    pfs=factors(H)
    dset={order(p) for p in pfs}
    if len(dset)!=1 or None in dset:continue
    d=next(iter(dset))
    step=math.lcm(d,2)
    for P in [3,5,7,11,29,37,97]:
        first=P+1+(1-(P+1))%step
        prod=1
        for c in range(0,5):
            if c>=1:
                want=min(pfs)>P and prod<=H<prod*(first+c*step)
                st,code=peer.verify_residual_bin(H,d,d,P,c,first,step,require_canonical_bracket=True)
                check((st=='PASS')==want,('AP/cutoff',H,d,P,c,st,code,want))
                if st=='PASS':
                    check(c>=len(pfs),('distinct prime upper bound',H,c,pfs))
                n+=1
                positive+=want
            prod*=first+c*step
print('AP/cutoff oracle',n,'positive',positive)
doc=json.loads(direction.read_text())
real=peer.verify_direction_bundle_bins(str(direction.parent))
check(real['status']=='PASS' and real['case_count']==8 and real['total_residual_bins']==6,real)
n=0
for row in doc['rows']:
    q,k,L=row['q'],row['k'],row['L']
    total=Fraction(0)
    for b in row['bins']:
        H=int(b['bin_hex'],16); d=b['d']; c=b['c']; first=b['first']; step=b['step']
        pfs=factors(H)
        check(all(p>22000000 for p in pfs),('cutoff',pfs))
        for p in pfs:
            # Independent divisor-order test, not brute for large primes.
            od=next(t for t in sorted({t for i in range(1,math.isqrt(L)+1) if L%i==0 for t in (i,L//i)}) if pow(2,t,p)==pow(3,t,p)==1)
            check(od==d,('exact order',H,d,od))
        check(c>=len(pfs),('count',H))
        total+=Fraction(c,d)*(Fraction(q,q-k) if d%q==0 else 1)
        n+=1
        print('real bin',L,H,d,c)
    check(total==Fraction(row['tail']),'tail mismatch')
print('real bundle',real)
# API guard cases
print('limit cutoff',peer.reject_all_small_factors(37,peer.MAX_CUTOFF_P+1))
print('limit d',peer.check_exact_order_support(37,peer.MAX_D+1,peer.MAX_D+1))
print('limit H',peer.check_exact_order_support(1<<peer.MAX_H_BITS,36,36))
check(peer.verify_residual_row(12,91,[{'H':91,'d':12,'c':1,'first':13,'step':12}],5)['status']!='PASS','mixed-order should reject')
# CLI bundle wrapper bypasses verify_residual_row: cutoff & direction domain not enforced.
# All-unit row accepts forged nonzero tail, invalid direction, nonpositive L; actual scope is residual-only.
def try_cli(name, rows):
    with tempfile.TemporaryDirectory() as td:
        Path(td,'direction.json').write_text(json.dumps({'rows':rows}))
        proc=subprocess.run([sys.executable,'-BO',str(Path(sys.argv[1],'w95_residual_order_peer.py')),'--verify-bundle',td],capture_output=True,text=True)
        print(name,'rc',proc.returncode,'out',proc.stdout.strip().replace('\n',' '),'err',proc.stderr.strip().splitlines()[-1:] )
        return proc.returncode
check(try_cli('UNIT_BAD_TAIL',[{'L':1,'residual_hex':'0x1','bins':[],'q':2,'k':1,'tail':'99'}])==0,'expected unit-tail bypass')
# Zero residual cancels combined product; valid order 7 should be rejected by 22M cutoff;
# canonical upper/lower bracket for small 7 cannot pass at 22M, so demonstrate only zero residual pass:
check(try_cli('ZERO_RESIDUAL',[{'L':1,'residual_hex':'0x0','bins':[{'H':0,'d':1,'c':0,'first':22000001,'step':2}],'tail':'0'}])!=0,'order invalid must reject')
# q=2, k=3 invalid gives negative tail -1/254800, accepted by bundle wrapper only.
r=next(r for r in doc['rows'] if r['L']==10701600)
mut=dict(r);mut.update(q=2,k=3,tail=str(Fraction(-2,254800)))
check(try_cli('NEGATIVE_DIRECTION_TAIL',[mut])==0,'expected invalid-direction bypass')
check(peer.verify_residual_row(mut['L'],int(mut['residual_hex'],16),[{'H':int(b['bin_hex'],16),**{k:b[k] for k in ('d','c','first','step')}} for b in mut['bins']],22000000,directional_q=2,directional_k=3,claimed_tail_str=mut['tail'])['status']=='REJECT','row API must reject invalid q/k')
# Fresh API trusts supplied G; test genuine L12 and fraudulent truncations.
actual=math.gcd(2**12-1,3**12-1)
check(actual==455,'gcd oracle')
for G,known,bound in [(1,[],'0'),(5,[[5,4,1]],'1/4'),(455,[[5,4,1],[7,6,1],[13,12,1]],'1/2')]:
    res=fresh.verify_residual_fraction_bound_certified(12,G,known,[],22000000,bound)
    print('fresh API supplied G',G,'actual',actual,res)
    check(res.get('passed') is True,('expected acceptance',G,res))
print('SCOPED AUDIT COMPLETE; NO GENERAL PROOF GATE PASS')
for label,data in [('EMPTY',''),('DUP_ZERO_EXTRA','0\t0\textra\n0\t0\tbogus\n'),('DESC','12\t5\n11\t4\n')]:
    with tempfile.TemporaryDirectory() as t:
        f=Path(t,'data.tsv');f.write_text(data)
        proc=subprocess.run([sys.executable,'-BO',str(Path(sys.argv[1],'w95_fresh_verifier.py')),'--check-tsv',str(f)],capture_output=True,text=True)
        print('fresh TSV',label,proc.returncode,proc.stdout.strip().replace('\n',' '))
        check(proc.returncode==0,'expected permissive parser')
