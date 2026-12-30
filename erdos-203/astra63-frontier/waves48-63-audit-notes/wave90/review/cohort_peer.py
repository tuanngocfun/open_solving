#!/usr/bin/env python3
"""Identity-only audit; never promotes proofs without independent exact GCD+arithmetic replay."""
import argparse,json,hashlib,collections
from pathlib import Path

def req(ok,msg):
    if not ok: raise ValueError(msg)
def unique(v, label):
    req(isinstance(v,list) and all(type(i) is int for i in v),f'{label}: non-integer IDs')
    req(len(set(v))==len(v),f'{label}: duplicates'); return set(v)
def load(p):
    def pairs(l):
        q={}
        for k,v in l:
            req(k not in q,f'{p}: duplicate key {k}'); q[k]=v
        return q
    return json.loads(p.read_text(),object_pairs_hook=pairs)
def eq(a,b,label): req(a==b,f'{label}: set mismatch {sorted(a^b)[:8]}')
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--repo',type=Path,required=True);p.add_argument('--source',type=Path,required=True);p.add_argument('--live',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    z=p.parse_args();b=z.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes';a=load(b/'wave89/review/cohort_reconciliation.json');w=load(b/'wave86/review/cohort_reconciliation.json');s=z.source; t1=load(z.live/'w90_t01_live.json');t2=load(z.live/'w90_t02_live.json');cert=load(s/'w90_new45_certificates.json');l=load(s/'WAVES_48_TO_90_DELTA_LEDGER.json')['ge100_verified_ledger']
    sharddir=b/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'; shards=[unique([int(x) for x in (sharddir/f's{n}_ge100.txt').read_text().splitlines() if x.strip()],f's{n}') for n in (17,18,19)];req([len(x) for x in shards]==[183,182,192],'shard cardinality');P=set.union(*shards);req(len(P)==sum(map(len,shards))==557,'shards not disjoint');eq(P,unique(w['population'],'w86 pop'),'w86 population');eq(P,unique(a['population'],'w89 pop'),'w89 population');eq(P,unique(t1['canonical_557_ids'],'t01 pop'),'t01 population')
    B=unique(a['prior_verified57'],'w89 prior57');eq(B,unique(w['certified57'],'w86 57'),'w86 prior');req(len(B)==57,'prior size');groups=[unique(v,f'w89:{k}') for k,v in a['independent_groups'].items()]; old=sum(map(len,groups));O=set.union(*groups);req(old==len(O)==28,'W89 groups disjoint');req(len(B&O)==0,'W89 baseline overlap');V=B|O;eq(V,unique(a['certified85'],'w89 85'),'baseline 85');eq(P-V,unique(a['remaining472'],'w89 remaining'),'W89 complement');req(len(V)==85 and len(P-V)==472,'baseline counts')
    rows=cert['rows']; N=unique([r['L'] for r in rows],'W90 cert rows');req(len(N)==cert['count']==45,'W90 count');req(N<=P-V,'new IDs out of scope or already certified');out=unique(a['outside45'],'outside45');eq(out,unique(w['outside_two_screens45'],'W86 outside45'),'outside45 outer');o=V&out;eq(o,unique(a['outside_certified12'],'outside12'),'outside12');remain=out-o;eq(remain,unique(a['outside_unverified33'],'outside33'),'outside33')
    prior=unique(a['unverified_prior34'],'prior34');n94=unique(a['unverified_new94'],'new94');claimed=unique(a['claimed213'],'claimed213');req(len(prior)==34 and len(n94)==94 and not (prior&n94),'128 cohort');eq(prior|n94,unique(a['claimed_unverified128'],'unverified128'),'128 union');eq(claimed-V,prior|n94,'claimed complement');req(len(out)==45 and len(o)==12 and len(remain)==33,'outside counts')
    x=unique([r['L'] for r in rows if r['cohort'].startswith('outside45_w90')],'W90 outside');y=unique([r['L'] for r in rows if r['cohort'].startswith('prior_w8788_w90')],'W90 prior');req(not x&y and x|y==N,'new cohorts partition');eq(x,remain,'new outside33');req(len(y)==12 and y<=prior,'prior12 incorrect');req(x<=n94,'outside33 must be previous unverified94');req(N<=claimed,'W90 unexpected outside W89 claimed population')
    W=V|N; R=P-W; req(len(W)==130 and len(R)==427,'conditional totals')
    for k,v in [('prior_w86_57_ids',B),('w89_replayed_28_ids',O),('w90_replayed_45_ids',N),('w90_outside45_33_ids',x),('w90_prior_w8788_12_ids',y),('cumulative_verified_130_ids',W),('remaining_open_427_ids',R),('quarantined_ids',set())]:eq(unique(t1[k],f'T01 {k}'),v,f'T01 {k}')
    for k,v in [('w89_outside12_ids',o),('w90_outside33_ids',x),('cleared_45_ids',out),('remaining_ids',set())]:eq(unique(t2[k],f'T02 {k}'),v,f'T02 {k}')
    for k,v in [('wave90_outside45_33_ids',x),('wave90_prior_w8788_12_ids',y),('cumulative_verified_130_ids',W)]:eq(unique(l[k],f'Delta {k}'),v,f'Delta {k}')
    expected={'public_total':557,'prior_w86_verified_57':57,'wave89_council_verified_28':28,'baseline_366e539_verified_85':85,'wave90_outside45_new_33':33,'wave90_prior_w8788_recovered_12':12,'wave90_new_verified_45':45,'cumulative_verified_130':130,'remaining_open_427':427,'live_replayed_in_gate_73':73,'quarantined_count':0,'uncertified_mr_count':0,'outside45_total':45,'outside45_w89_verified_12':12,'outside45_w90_verified_33':33,'outside45_remaining':0}
    req(all(l[k]==v for k,v in expected.items()),'delta counts mismatch')
    maps=[]
    for name in ('w90_new45_direct.tsv','w90_new45_modular.tsv'):
        d={}
        for line in (s/name).read_text().splitlines():
            if not line.strip():continue
            k,v=line.split();k=int(k);req(k not in d,f'{name} duplicate');d[k]=int(v,16)
        eq(set(d),N,name);maps.append(d)
    req(maps[0]==maps[1]=={r['L']:int(r['gcd_hex'],16) for r in rows},'stored GCD records mismatch')
    directional=unique(w['remaining_direction455'],'direction455'); packing=unique(w['remaining_pack119'],'pack119');cartesian=unique(w['remaining_cart86'],'cart86');req(cartesian <= packing <= directional,'screen nesting');eq(R,R&directional,'remaining directional');req(packing<=R,'packing changed unexpectedly')
    pending_claims=claimed-W;req(len(pending_claims)==83,'pending claim count');eq(pending_claims,(prior-y)|(n94-x),'pending claims groups')
    result={'status':'PASS_MEMBERSHIP_ONLY_CONDITIONAL_ON_FRESH_MATH','counts':{'population':len(P),'w86_prior':len(B),'w89_independent':len(O),'baseline':len(V),'new_ids':len(N),'new_outside':len(x),'new_prior':len(y),'if_all_new_proofs_pass':len(W),'if_all_new_proofs_pass_remaining':len(R),'if_all_new_proofs_pass_claims_still_unverified':len(pending_claims),'prior_claims_still_unverified':len(prior-y),'new_claims_still_unverified':len(n94-x),'remaining_directional':len(R&directional),'remaining_packing':len(R&packing),'remaining_cartesian':len(R&cartesian),'all_source_gcd_tsv_records_identical':True},'canonical_557_ids':sorted(P),'baseline_85_ids':sorted(V),'new_45_ids':sorted(N),'new_outside_33_ids':sorted(x),'new_prior12_ids':sorted(y),'conditional_130_ids':sorted(W),'conditional_remaining_427_ids':sorted(R),'conditional_unverified83_ids':sorted(pending_claims),'conditional_prior22_ids':sorted(prior-y),'conditional_new61_ids':sorted(n94-x),'sha256':{f's{n}':hashlib.sha256((sharddir/f's{n}_ge100.txt').read_bytes()).hexdigest() for n in (17,18,19)}}
    z.out.write_text(json.dumps(result,indent=2)+'\n');print(result['status'],result['counts'])
if __name__=='__main__':main()
