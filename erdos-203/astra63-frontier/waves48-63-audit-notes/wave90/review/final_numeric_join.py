#!/usr/bin/env python3
"""Join independent full GCD receipts to W90 certificate data, then recompute exact arithmetic."""
import argparse
import json
import math
import hashlib
from collections import Counter
from fractions import Fraction
from pathlib import Path
import sympy

def require(x, desc):
    if not x: raise ValueError(desc)

def rows_by_l(rows):
    result = {r['L']: r for r in rows}
    require(len(result)==len(rows), 'duplicate certificate IDs')
    return result

def gcd_routes(path, tagged=False):
    out={}
    for ln in path.read_text().splitlines():
        vals=ln.split()
        if tagged:
            if vals[0]!='G': continue
            vals=vals[1:]
        require(len(vals)==3, ('row shape',path.name))
        l,a,b=vals
        l=int(l)
        require(l not in out,('duplicate GMP ID',path.name,l))
        out[l]=(int(a,16),int(b,16))
    return out

def trial_prime(p):
    return isinstance(p,int) and p>=5 and p%2==1 and all(p%x for x in range(3,math.isqrt(p)+1,2))

def orders_and_valuations(p,e,v,L):
    require(trial_prime(p) and L%e==0 and e>0 and v>0, ('prime, order domain',L,p,e,v))
    require(pow(2,e,p)==pow(3,e,p)==1,('common order',L,p,e))
    require(all(not(pow(2,e//q,p)==pow(3,e//q,p)==1) for q in sympy.factorint(e)),('minimal exact order',L,p,e))
    require(pow(2,L,p**v)==pow(3,L,p**v)==1 and not(pow(2,L,p**(v+1))==pow(3,L,p**(v+1))==1),('valuation',L,p,v))

def local_projection(p,e,Q,n):
    g=math.gcd(e,Q)
    u,v=(pow(a,e//g,p) for a in (2,3))
    labels=Counter((n[0]*i+n[1]*j)%Q for i in range(Q) for j in range(Q) if pow(u,i,p)*pow(v,j,p)%p==1)
    require(sum(labels.values())==Q*Q//g and len(set(labels.values()))==1, ('local torus imbalance',p,e,Q,n))
    return g,len(labels)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source',type=Path,required=True)
    ap.add_argument('--review',type=Path,required=True)
    args=ap.parse_args()
    p=args.review; source=args.source
    cert=rows_by_l(json.loads((source/'w90_new45_certificates.json').read_text())['rows'])
    require(len(cert)==45,'unexpected certificate count')
    ids=sorted(cert)
    receipts={}
    peer={}
    for i,(label,raw,tagged) in enumerate([('a','replay_a_mersenne.tsv',False),('b','replay_b_gcd.tsv',False),('c','replay_c_gmp.tsv',True)]):
        rr=gcd_routes(p/raw,tagged)
        rj=json.loads((p/f'replay_{label}.json').read_text())
        require(rj['status']=='PASS',f'peer {label} not PASS')
        pj=rows_by_l(rj['rows'])
        require(set(rr)==set(pj)==set(ids[i*15:i*15+15]),('cohort mismatch',label))
        receipts.update(rr)
        peer.update(pj)
    # Cross-check independently derived census and ledger identities, not just cardinalities.
    co=json.loads((p/'cohort_peer.json').read_text())
    require(set(ids)==set(co['new_45_ids']),'new cohort identity')
    baseline=co['baseline_85_ids']; population=co['canonical_557_ids']
    require(len(set(baseline))==len(baseline)==85 and len(set(population))==len(population)==557,'prior/population identity')
    require(set(ids).isdisjoint(baseline) and set(ids)<=set(population),'new identities overlap or out-of-universe')
    require(set(co['new_outside_33_ids'])|set(co['new_prior12_ids'])==set(ids) and set(co['new_outside_33_ids']).isdisjoint(co['new_prior12_ids']),'new partitions incorrect')
    distinct_residual=set(); total_residual=0; total_known=0; local_checks=0; local_points=0; bin_count=0
    out=[]
    for L in ids:
        r=cert[L]; q=peer[L]
        G=int(r['gcd_hex'],16)
        require(receipts[L]==(G,G), ('fresh independent GMP disagreement',L))
        require(int(r['direct_gcd_hex'],16)==G==int(r['modular_gcd_hex'],16),('submitted GCD disagreement',L))
        h=hashlib.sha256(format(G,'x').encode()).hexdigest()
        require(h==r['gcd_sha256'] and G.bit_length()==r['gcd_bits'],('hash/bits mismatch',L))
        require(q['known_count']==r['known_count']==len(r['known']),'known count mismatch')
        require(q.get('status','PASS')=='PASS' and q.get('actual_dual_gcd_recomputed',True) is True and q.get('direct_modular',True) is True,('peer flags',L))
        known={}
        for prime,e,v in r['known']:
            require(prime not in known and prime<=22_000_000,('known duplicate/cutoff',L,prime))
            orders_and_valuations(prime,e,v,L)
            known[prime]=(e,v)
        total_known+=len(known)
        R=int(r['residual_hex'],16)
        require(R>0 and math.prod(prime**v for prime,(e,v) in known.items())*R==G,('gcd conservation',L))
        residual={}
        seen_d=set()
        for b in r['bins']:
            d,c,step,first=(b[k] for k in ('d','c','step','first'))
            z=int(b['bin_hex'],16)
            require(d>0 and L%d==0 and d not in seen_d and c>0 and z>1,('bin domain',L,d))
            seen_d.add(d)
            require(step==math.lcm(d,2) and first==1+((22_000_000-1)//step+1)*step, ('AP law',L,d))
            require(math.prod(first+i*step for i in range(c))<=z<math.prod(first+i*step for i in range(c+1)),('capacity',L,d))
            fs=sympy.factorint(z)
            require(len(fs)<=c and math.prod(int(prime)**int(v) for prime,v in fs.items())==z,('bin factor product/count',L,d))
            for prime,v in fs.items():
                prime=int(prime);v=int(v)
                require(prime>22_000_000 and prime not in known and prime not in residual,('residual cutoff/overlap',L,prime))
                orders_and_valuations(prime,d,v,L)
                residual[prime]=(d,v)
                distinct_residual.add(prime)
            bin_count+=1
        total_residual+=len(residual)
        require(math.prod(prime**v for prime,(e,v) in residual.items())==R,('residual reconstruction',L))
        if 'residual_factors' in q:
            require(sorted(q['residual_factors'])==sorted([prime,e,v] for prime,(e,v) in residual.items()),('peer residual mismatch',L))
        if 'known' in q:
            require(q['known']==r['known'],('peer known mismatch',L))
        if 'bins' in q:
            require(q['bins']==r['bins'],('peer bin mismatch',L))
        Qs,ns,ks,Ss=(r[k] for k in ('moduli','dirs','ks','selected'))
        require(len(Qs)==len(ns)==len(ks)==len(Ss),'stripe dimensions')
        for i,(Q,n,k,S) in enumerate(zip(Qs,ns,ks,Ss)):
            require(Q>1 and L%Q==0 and len(sympy.factorint(Q))==1 and all(math.gcd(Q,t)==1 for t in Qs[:i]),('CRT',L,Q))
            require(len(n)==2 and math.gcd(*n,Q)==1 and 0<k<Q and len(S)==len(set(S))==k and set(S)<=set(known),('stripe',L,Q))
        known_bound=Fraction()
        for prime,(e,v) in known.items():
            mult=Fraction(1);omit=False
            for Q,n,k,S in zip(Qs,ns,ks,Ss):
                g,s=local_projection(prime,e,Q,n)
                local_checks+=1;local_points+=Q*Q
                if prime in S: 
                    require(g==Q and s==1,('selected event projection',L,prime,Q))
                    omit=True
                mult*=min(Fraction(Q,s),Fraction(Q,Q-k))
            if not omit: known_bound+=mult/e
        tail=Fraction()
        for b in r['bins']:
            d,c=b['d'],b['c']
            tail+=Fraction(c,d)*math.prod(min(Fraction(math.gcd(Q,d)),Fraction(Q,Q-k)) for Q,k in zip(Qs,ks))
        exact_res=Fraction()
        for prime,(e,v) in residual.items():
            m=Fraction(1)
            for Q,n,k in zip(Qs,ns,ks):
                g,s=local_projection(prime,e,Q,n)
                m*=min(Fraction(Q,s),Fraction(Q,Q-k))
            exact_res+=m/e
        require(exact_res<=tail,('exact residual exceeds reported tail',L))
        bound=known_bound+tail
        require(0<bound<1 and (known_bound,tail,bound,1-bound)==tuple(Fraction(r[x]) for x in ('known_bound','tail','bound','margin')),('bound mismatch',L))
        require((known_bound,tail,bound)==tuple(Fraction(q[x]) for x in ('known_bound','tail','total' if 'total'in q else 'bound')),('peer rational mismatch',L))
        out.append({'L':L,'status':'PASS','gcd_sha256':h,'known_count':len(known),'residual_factors':[[prime,e,v] for prime,(e,v) in sorted(residual.items())],'known_bound':str(known_bound),'tail':str(tail),'bound':str(bound),'margin':str(1-bound),'exact_residual_bound':str(known_bound+exact_res)})
    worst=max(out,key=lambda r:Fraction(r['bound']))
    result={'status':'PASS','scope':'finite-period exclusions only','fresh_dual_gcd_joined':len(receipts),'known_prime_incidences':total_known,'residual_prime_incidences':total_residual,'unique_residual_primes':len(distinct_residual),'residual_bins':bin_count,'local_torus_checks':local_checks,'local_torus_points':local_points,'baseline_certified':len(baseline),'new_certified':len(out),'cumulative_certified':len(set(baseline)|set(ids)),'remaining':len(set(population)-set(baseline)-set(ids)),'outside_new':len(co['new_outside_33_ids']),'prior_new':len(co['new_prior12_ids']),'worst':worst,'rows':out}
    (p/'final_numeric_join.json').write_text(json.dumps(result,indent=2)+'\n')
    print({k:v for k,v in result.items() if k not in ('rows','worst')}); print('worst:',worst['L'],worst['bound'])
if __name__=='__main__':main()
