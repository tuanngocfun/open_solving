#!/usr/bin/env python3
"""Public IDs and finite census independent reconciliation; no historical/private queue read."""
from pathlib import Path
import argparse, json, hashlib, subprocess, tempfile, math
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
import sympy as sp
def need(ok,msg):
    if not ok: raise ValueError(msg)
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--repo',required=True,type=Path)
    ap.add_argument('--ledger',required=True,type=Path)
    ap.add_argument('--out',required=True,type=Path)
    a=ap.parse_args()
    b=a.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
    pub=b/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
    groups={}
    for s in (17,18,19):
        for typ in ('in95_100','ge100'):
            xs=list(map(int,(pub/f's{s}_{typ}.txt').read_text().split()))
            need(xs==sorted(set(xs)),'list duplicate')
            groups[(s,typ)]=set(xs)
    need(all(not x&y for x,y in combinations(groups.values(),2)),'public shards overlap')
    ge={L:s for s in (17,18,19) for L in groups[s,'ge100']}
    need(len(ge)==557 and len(set.union(*groups.values()))==1126,'public counts')
    old=set(map(int,(b/'wave67/provenance-w64/selected/wave_62/w62_s5_dir2_s19/s19_in95_100.txt').read_text().split()))
    need(old<=groups[19,'in95_100'],'old subset')
    gap=groups[19,'in95_100']-old
    cert=json.loads((b/'wave79/review/finite/exact_support_certificate.json').read_text())['rows']
    gmp_rows=[x.split() for x in (b/'wave80/review/finite/gmp-product-equality.tsv').read_text().splitlines()]
    gmp={int(L):int(bits) for L,bits,v in gmp_rows if v=='EXACT_MATCH'}
    need(len(cert)==len(gmp_rows)==len(gap)==85 and {r['L'] for r in cert}==set(gmp)==gap,'S19 support')
    p_order={}
    def order(p):
      if p not in p_order:
        need(sp.isprime(p),'composite')
        p_order[p]=math.lcm(int(sp.n_order(2,p)),int(sp.n_order(3,p)))
      return p_order[p]
    c=Counter(); worst=(F(0),0); maxval=0
    for r in cert:
        L=r['L']; rows=r['prime_powers']; unique=set(); prod=1; mass=F(0)
        for p,e,k in rows:
            need(p not in unique and order(p)==e and L%e==0,'S19 order/duplicate')
            unique.add(p); pk=p**k
            need(pow(2,L,pk)==pow(3,L,pk)==1,'multiplicity lower')
            need(not pow(2,L,pk*p)==pow(3,L,pk*p)==1,'multiplicity upper')
            mass+=F(1,e); prod*=pk; c['valuation']+=k; maxval=max(maxval,k)
            c['known' if p<=22000000 else 'residual']+=1
        need(prod==int(r['product']) and prod.bit_length()==gmp[L]==r['G_bits'] and mass==F(r['qTot'])<1,'S19 product/mass')
        worst=max(worst,(mass,L))
    s19={'ids':len(gap),'old_ids':len(old),'distinct_primes':len(p_order),'order_values':len(set(p_order.values())),'known':c['known'],'residual':c['residual'],'occurrences':c['known']+c['residual'],'valuation':c['valuation'],'max_val':maxval,'worst_mass':str(worst[0]),'worst_L':worst[1]}
    # Recompute public support with pinned census executable then verify order by independent SymPy.
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/'census'
        subprocess.run(['g++','-std=c++17','-O3',str(b/'wave79/review/finite/census_known_orders.cpp'),'-o',str(exe)],check=True)
        raw=subprocess.check_output([str(exe),'22000000',*map(str,sorted(ge))])
    pairs=set(); es=set(); lp=set(); masses={L:F(0) for L in ge}; counts=Counter()
    for line in raw.decode().splitlines():
        L,p,e=map(int,line.split())
        need(L in ge and (L,p) not in lp and order(p)==e and L%e==0,'GE100 support')
        lp.add((L,p)); pairs.add((p,e)); es.add(e); masses[L]+=F(1,e); counts[ge[L]]+=1
    need(len(lp)==49240 and len(pairs)==10157 and len(es)==9169 and all(m>=1 for m in masses.values()),'GE100 counts')
    pilot=json.loads((b/'wave82/review/council/ge100_peer.json').read_text())
    pids={int(v['L']):s for s,v in pilot.items() if s in ('S17','S18','S19')}
    need(len(pids)==3 and all(ge[L]==int(s[1:]) and F(pilot[s]['net'])<1 for L,s in pids.items()),'pilot IDs')
    delta=json.loads((b/'wave83/source/WAVES_48_TO_83_DELTA_LEDGER.json').read_text())['wave83_deltas']['direction_1_ge100_batch10']
    new={int(v['id']):v['shard'] for v in delta['newly_excluded_ids']}
    need(len(new)==10 and len(delta['newly_excluded_ids'])==10 and not set(new)&set(pids),'new/old overlap')
    need(all(ge[L]==int(s[1:]) for L,s in new.items()),'new IDs shard')
    need(all(F(v['bound'])<1 for v in delta['newly_excluded_ids']),'reported bound')
    batch84=json.loads(a.ledger.read_text())['wave84_deltas']['direction_1_ge100_batch10_failclosed']
    newer={int(v['id']):v['shard'] for v in batch84['newly_excluded_ids']}
    need(len(newer)==10 and len(batch84['newly_excluded_ids'])==10 and not set(newer)&(set(new)|set(pids)),'W84 new/old overlap')
    need(all(ge[L]==int(s[1:]) for L,s in newer.items()),'W84 new IDs shard')
    need(all(F(v['bound'])<1 for v in batch84['newly_excluded_ids']),'W84 reported bound')
    closed=set(pids)|set(new)|set(newer)
    need(len(closed)==23 and len(set(ge)-closed)==534,'exact ID union')
    manifest_counts={}
    for rel,n in [('source',14),('review',86)]:
        d=b/'wave83'/rel
        keys=set()
        for line in (d/'SHA256SUMS.txt').read_text().splitlines():
            expect,path=line.split(None,1)
            relpath=Path(path.lstrip('*')).as_posix()
            need(relpath not in keys and not Path(relpath).is_absolute() and '..' not in Path(relpath).parts,'unsafe duplicate manifest path')
            keys.add(relpath)
            need(hashlib.sha256((d/relpath).read_bytes()).hexdigest()==expect,'manifest hash mismatch')
        need(len(keys)==n and keys=={z.relative_to(d).as_posix() for z in d.rglob('*') if z.is_file() and z.name!='SHA256SUMS.txt'},'manifest incomplete')
        manifest_counts[rel]=len(keys)
    need(subprocess.check_output(['git','-C',str(a.repo),'rev-parse','HEAD']).decode().strip()=='9bc26314f58b79f950fc30ef8277b8be8708ad64','head mismatch')
    out={'status':'PASS','W83_manifest_counts':manifest_counts,'s19':s19,'ge100':{'public_ids':len(ge),'occurrences':len(lp),'distinct_prime_order_pairs':len(pairs),'distinct_order_values_e':len(es),'census_digest':hashlib.sha256(raw).hexdigest(),'all_additive_mass_ge1':True,'occurrences_by_shard':dict(counts)},'pilot_and_batch10_ID_join':{'pilot_ids':sorted(pids),'batch10_ids':sorted(new),'batch84_ids':sorted(newer),'combined':len(closed),'remaining':len(set(ge)-closed),'new_membership_and_disjointness_verified':True,'bound_recomputation_in_T01_not_this_script':True}}
    a.out.write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
