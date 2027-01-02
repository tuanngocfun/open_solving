"""Exact consistency checks for W85 live mathematical records (not proof of row provenance)."""
import argparse, copy, json, math, pathlib, sys
from fractions import Fraction as F
BATCH={10726560,10680120,10698480,10433280,10756800,10999800,10522512,10846800,10555776,10832400}
def need(x,msg):
    if not x: raise ValueError(msg)
def t01(d):
    prior=d['prior_25_reverification']; new=d['w85_batch10_r21_30_results']
    ids=[r['L'] for r in prior+new]
    need(len(prior)==25 and len(new)==10 and len(set(ids))==35,'period uniqueness/cardinality')
    need(set(r['L'] for r in new)==BATCH,'batch ID equality')
    need(set(d['w85_batch10_summary']['newly_excluded_ids'])==BATCH and len(d['w85_batch10_summary']['newly_excluded_ids'])==10,'summary ID equality')
    for r in prior+new:
        L=r['L']; need(r['id']==L,'row ID mismatch')
        pairs=r['matched_pairs']; used=set()
        for p in pairs:
            x,y=p['p'],p['q']; e,f=p['e_p'],p['e_q']
            need(x!=y and x not in used and y not in used,'pairs not disjoint')
            used.update((x,y))
            need(L%e==0 and L%f==0 and e*f==p['product_orders'] and math.gcd(e,f)==p['gcd_orders'] and p['subgroup_size']==e*f and F(p['overlap'])==F(1,e*f),'pair arithmetic')
        need(len(pairs)==r['matched_pairs_count'],'pair count mismatch')
        need(sum((F(p['overlap']) for p in pairs), F(0))==F(r['matching_charge']),'pair charge sum')
        net=F(r['additive_mass'])-F(r['matching_charge'])
        need(net==F(r['known_only_net']),'known net')
        bins=r['residual_order_bins']; residual=int(r['residual_cofactor'],16)
        need(math.prod(int(b['residual_hex'],16) for b in bins)==residual,'partition reconstruction')
        need(len({b['order'] for b in bins})==len(bins),'duplicate residual order')
        need(all(L%b['order']==0 for b in bins),'order does not divide L')
        for b in bins:
            fact=math.prod(x['p']**x['valuation'] for x in b['certified_primes'])
            co=math.prod(int(x,16) for x in b['uncertified_cofactors'])
            need(fact*co==int(b['residual_hex'],16),'factor product mismatch')
        tail=sum((F(b['bin_tail_bound']) for b in bins),F(0))
        ap=sum((F(b['ap_count_cap'],b['order']) for b in bins),F(0))
        need(tail==F(r['tail_bound_failclosed']) and ap==F(r['tail_bound_conservative_ap']),'tail sum mismatch')
        need(net+tail==F(r['exact_bound'])<1 and r['excluded'] is True,'strict exact upper bound')
        need(net+ap==F(r['conservative_ap_bound']),'AP bound sum')
        need(r['excluded_under_pure_ap_cap']==(net+ap<1),'AP scope flag')
    return len(prior+new)
def t02(d):
    rows=d['checks']['part_b_disjoint_blocks']['flipped_targets']
    need(len(rows)==len(set(r['L'] for r in rows))==101,'flipped row uniqueness')
    for r in rows:
        used=set(); savings=[]
        for b in r['witness_blocks']:
            ps,es=b['primes'],b['orders']
            need(len(ps)==len(set(ps))==len(es)==b['size'] and b['size'] in (2,3,4),'block cardinality')
            need(not used.intersection(ps),'overlapping block')
            used.update(ps)
            need(all(r['L']%e==0 for e in es),'block order does not divide period')
            # Cartesian uniform events: union=1-product(1-1/e)
            sv=sum((F(1,e) for e in es),F(0))-1+math.prod(1-F(1,e) for e in es)
            need(sv==F(b['saving']) and sv>0,'block saving mismatch')
            savings.append(sv)
        net=F(r['mass'])-sum(savings,F(0))
        need(net==F(r['block_net'])<1 and 1-net==F(r['block_margin']),'block screen arithmetic')
    return len(rows)
def t03(d):
    c=d['checks']; f=c['part_a_arbitrary_modulus_fiber_law']; rs=f['rows']
    need(len(rs)==len({(r['Q'],r['p']) for r in rs})==15,'fiber rows unique')
    cats=set()
    for r in rs:
        Q,p,e,q1,q2=(r[k] for k in ('Q','p','e_p','q1','q2')); g=math.gcd(Q,e)
        cat='both' if e%q1==0 and e%q2==0 else 'only_q1' if e%q1==0 else 'only_q2' if e%q2==0 else 'neither'
        need(Q==q1*q2 and cat==r['category'] and g==r['g'],'fiber category/gcd')
        need(F(r['conditional_mass_on_support'])==F(g,e) and r['support_cells_per_target']==Q*Q//g and r['total_cells']==Q*Q,'fiber mass')
        cats.add((Q,cat))
    need(len(cats)==8,'all modulus categories')
    rs=c['part_a_mixed_background_theorem']['rows']
    need(len(rs)==3,'mixed rows count')
    for r in rs:
        q,e,k,L0,L=(r[x] for x in ('q','e_p','k','L0','L'))
        U=F(r['U']); vals={F(x) for x in r['conditional_mass_on_uncovered_support']}
        need(q*k==e and math.lcm(e,L0)==L and U<1,'background dimensions')
        need(F(r['exact_1_over_k'])==F(1,k) and r['coprime_k_L0']==(math.gcd(k,L0)==1),'background independence condition')
        need(bool(vals) and all(0<=v<=min(1,F(k)**-1/(1-U)) for v in vals),'background conditional bound')
        need((vals=={F(1,k)})==r['coprime_k_L0'],'background values')
    pilot=c['part_b_integer_offset_pilot']; res=pilot['result']
    need(sum(res['direction_counts_mod2'].values())==res['even_prime_count']==70,'integer direction census')
    need(F(res['total_additive_mass'])==F(pilot['exact_sum_1_over_ep']),'integer mass consistency')
    return 18
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--live-dir',required=True)
    p.add_argument('--out',required=True)
    p.add_argument('--only',nargs='+',choices=('T01','T02','T03'),default=('T01','T02','T03'))
    a=p.parse_args()
    results={}
    for tid,fn in [('T01',t01),('T02',t02),('T03',t03)]:
        if tid not in a.only: continue
        path=pathlib.Path(a.live_dir)/('w85_'+tid.lower()+'_live.json')
        try:
            d=json.loads(path.read_text())
            n=fn(d)
            results[tid]={'status':'PASS','records':n}
        except Exception as ex:
            results[tid]={'status':'FAIL','reason':str(ex)}
    out={'status':'PASS' if all(r['status']=='PASS' for r in results.values()) else 'FAIL','tracks':results}
    pathlib.Path(a.out).write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out))
    return 0 if out['status']=='PASS' else 1
if __name__=='__main__': raise SystemExit(main())
