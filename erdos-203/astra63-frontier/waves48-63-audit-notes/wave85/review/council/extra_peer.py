import argparse, json, math
from pathlib import Path
from fractions import Fraction as F

def need(ok,msg):
    if not ok:raise ValueError(msg)

def factors(n):
    ans=[]
    for p in range(2,math.isqrt(n)+1):
        if p*p>n:break
        if n%p==0:
            ans.append(p)
            while n%p==0:n//=p
    if n>1:ans.append(n)
    return ans

def order(p):
    e=p-1
    for q in factors(e):
        while e%q==0 and pow(2,e//q,p)==pow(3,e//q,p)==1:e//=q
    return e

def row(p,e,q):
    a,b=pow(2,e//q,p),pow(3,e//q,p)
    gen=a if a!=1 else b
    need(gen!=1,'minimal joint order')
    logs={pow(gen,k,p):k for k in range(q)}
    need(len(logs)==q and a in logs and b in logs,'order-q coordinates')
    return logs[a],logs[b]

def main():
    pa=argparse.ArgumentParser()
    pa.add_argument('--council',type=Path,required=True)
    pa.add_argument('--live',type=Path,required=True)
    pa.add_argument('--out',type=Path,required=True)
    args=pa.parse_args()
    base=args.council
    d=json.load(open(base/'block_peer.json'))
    L=d['L']; need(L==10137600,'period')
    inv={int(p):int(e) for p,e in (line.split() for line in (base/'block_peer_inventory.tsv').read_text().splitlines())}
    vals=d['prime_valuations'];need(set(inv)=={p for p,v in vals} and len(inv)==len(vals)==84,'factor inventory')
    G=int(d['gcd_hex'],16)
    s=(base/'extra_modular_gcd.tsv').read_text().split()
    need(int(s[0])==L and int(s[1],16)==G,'independent modular GCD mismatch')
    need(math.prod(p**v for p,v in vals)==G,'factorization product')
    for p,v in vals:
        need(p>=5 and v>=1 and factors(p)==[p],'primality')
        e=order(p)
        need(e==inv[p] and L%e==0,'joint order')
    seen=set();save=F(0);rank_checks=[]
    for block in d['blocks']:
        ps=block['primes'];es=block['orders']
        need(len(ps)==len(set(ps)) and not set(ps)&seen and all(inv[p]==e for p,e in zip(ps,es)),'block support')
        seen.update(ps)
        for q in sorted(set(f for e in es for f in factors(e))):
            rows=[row(p,e,q) for p,e in zip(ps,es) if e%q==0]
            need(1<=len(rows)<=2,'rank dimension')
            if len(rows)==2:
                (a,b),(c,f)=rows; need((a*f-b*c)%q!=0,'dependent rows')
            rank_checks.append([ps,q,rows])
        saving=sum((F(1,e) for e in es),F(0))-1+math.prod(F(e-1,e) for e in es)
        need(saving==F(block['saving']),'overlap saving')
        save+=saving
    mass=sum((F(1,e) for e in inv.values()),F(0))
    net=mass-save
    need(mass==F(d['mass']) and save==F(d['saving']) and net==F(d['net'])<1,'strict bound')
    t=json.load(open(args.live/'w85_t01_live.json'))
    prior=t['prior_25_reverification'];batch=t['w85_batch10_r21_30_results']
    promote=json.load(open(base.parent/'promoted/independent.json'))['rows']
    ids=[r['L'] for r in prior+batch+promote]
    need(len(ids)==len(set(ids))==38 and L not in ids,'cohort distinctness')
    blocks=json.load(open(base.parent/'blocks/independent.json'))
    known_ids={r['L'] for r in blocks['exact_pack_flips']}
    need(L in known_ids and len(known_ids)==102,'screen witness scope')
    args.out.write_text(json.dumps(dict(status='PASS',L=L,verified_factors=len(vals),gcd_bits=G.bit_length(),gcd_hex=hex(G),mass=str(mass),saving=str(save),net=str(net),margin=str(1-net),rank_checks=rank_checks,prior_count=len(ids),cumulative_count=len(ids)+1,remaining=557-len(ids)-1),indent=2)+'\n')
if __name__=='__main__':main()
