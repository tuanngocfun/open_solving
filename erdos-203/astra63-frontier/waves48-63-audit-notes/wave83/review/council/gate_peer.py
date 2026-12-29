#!/usr/bin/env python3
"""Reconcile actual live gate output to independently computed W83 evidence."""
import argparse, hashlib, json, math
from fractions import Fraction as F
from pathlib import Path

def need(x, msg):
    if not x: raise ValueError(msg)

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--review', type=Path, required=True); ap.add_argument('--out',type=Path,required=True); args=ap.parse_args()
    R=args.review
    def j(p): return json.loads((R/p).read_text())
    p=j('preflight.json');g=p['unified_gate'];t=g['tracks']
    expect=dict(zip((f'T{i:02}' for i in range(1,10)),[12,18,12,15,15,13,21,9,6]))
    need(p['status']==g['status']=='PASS' and p['errors']==g['errors']==[],'gate failure')
    need(p['head']==g['repo_head']=='035e23d5e6073bad03737d4460c7500e370c69a0','pin')
    need(p['pins_total']==p['pins_verified']==664 and p['payload_hashes_verified']==14 and p['zip_entries']==15,'archive')
    need(p['neg_tests_total']==p['neg_tests_rejected']==17,'archive neg')
    need(set(t)==set(g['executed_tracks'])==set(expect) and g['tracks_passed']==g['tracks_total']==9,'tracks')
    for k,v in t.items():
        need(v['status']=='PASS' and len(v['checks'])==expect[k] and all(x is True for x in v['checks'].values()),k)
    need(sum(expect.values())==g['total_checks_passed']==121,'total')
    pins=j('gate/independent_pins.json')
    need(pins['unique_pins']==pins['git_blobs_exact']==pins['worktree_exact']==664,'independent pins')
    for k,filename in [('T08','gate/t08_live.json'),('T09','gate/t09_live.json')]:
        o=j(filename); live=t[k]
        ignored={'elapsed_ms','runtime_ms'}
        need({a:b for a,b in o.items() if a not in ignored}=={a:b for a,b in live.items() if a not in ignored},k+' independently rerun')
    need(t['T08']['neg_tests_total']==t['T08']['neg_tests_rejected']==152 and t['T08']['positive_controls_accepted']==9,'mock counts')
    need(t['T09']['negative_schema_tests_rejected']==len(t['T09']['negative_schema_tests'])==24,'schema controls')
    need(t['T09']['cert_stats']['distinct_primes']==90 and t['T09']['cert_stats']['pocklington_tree_nodes']==100,'certs')
    independent=j('ge100/independent.json'); byL={x['L']:x for x in independent['periods']}
    live=t['T01']['w82_pilot_reverification']+t['T01']['batch10_results']
    need(len(byL)==len(live)==13 and set(byL)=={x['L'] for x in live},'period keys')
    def frac(x):
        f=F(x['fraction']);need(f==F(int(x['numerator']),int(x['denominator'])),'fraction fields');return f
    for x in live:
        y=byL[x['L']];L=x['L']
        need(int(x['shard'][1:])==y['shard'],'shard')
        support={a:(b,c) for a,b,c in y['factors']}
        need(len(support)==len(y['factors']) and all(L%b==0 for a,b,c in y['factors']),'support')
        gcd=math.prod(a**c for a,b,c in y['factors'])
        need(gcd==int(x['gcd_hex'],16)==int(y['gcd_hex'],16) and gcd.bit_length()==x['gcd_bits'],'gcd equality to fresh direct computation')
        need(hashlib.sha256(x['gcd_hex'].encode('ascii')).hexdigest()==x['gcd_sha256'],'gcd hash')
        known={a:(b,c) for a,(b,c) in support.items() if a<=t['T01']['sieve_limit']}
        residual={a:(b,c) for a,(b,c) in support.items() if a not in known}
        need(len(known)==x['known_prime_count'],'known count')
        need(math.prod(a**c for a,(b,c) in residual.items())==int(x['residual_hex'],16),'residual')
        mass=sum(F(1,b) for b,c in known.values()); tail=sum(F(1,b) for b,c in residual.values())
        pairs=[(z['p'],z['e_p'],z['q'],z['e_q']) for z in x['matched_pairs']]
        need(pairs==[tuple(v) for v in y['matched_pairs']],'match provenance')
        endpoints=[a for a,b,c,d in pairs]+[c for a,b,c,d in pairs]
        need(len(endpoints)==len(set(endpoints)),'matching disjoint')
        need(all(known[a][0]==b and known[c][0]==d for a,b,c,d in pairs),'matching membership')
        charge=sum(F(1,b*d) for a,b,c,d in pairs)
        need(mass==frac(x['additive_mass'])==F(y['mass']) and charge==frac(x['matching_charge'])==F(y['charge']),'known charge')
        need(tail==frac(x['tail_bound_certified'])==F(y['tail'])==F(y['ap_tail_upper_bound']),'residual charge')
        need(mass-charge+tail==frac(x['full_net_upper_bound'])==frac(x['full_net_upper_bound_ap_cap'])==F(y['full_upper_bound'])<1,'full charge')
        need(mass-charge==frac(x['known_only_net']),'known net')
    need(t['T01']['remaining_positive_known_margin_count']==independent['positive_margin']==306,'positive margins')
    need([x['L'] for x in t['T01']['batch10_results']]==[x['L'] for x in independent['top25'][:10]],'ranking')
    cover=j('cover/independent_cover.json')['classification']
    for q,x in t['T02']['modular_classification'].items():
        y=cover[q]; need((x['c_only'],x['d_only'],x['both'],x['mandatory_equations'],x['forcing_rectangles'])==(y['c_only'],y['d_only'],y['both'],y['rows'],y['rectangles']),'T02 partition')
        need([x['coeff_rank'],x['augmented_rank'],x['consistent_nonzero_tilt']]==y['rank'],'T02 rank')
    for k,(n,c) in cover['17']['omission_tests'].items():
        need(t['T02']['q17_omission_tests_74eq'][k]=={'tested':n,'consistent':c},'omission')
    crt=j('crt/independent_crt.json')
    for x,y in zip(t['T03']['crt_boundary'],crt['crt']):
        need((x['q1'],x['q2'],x['naive_product']['failed_pairs'])==(y['q'],y['r'],y['failure_count']),'CRT counts')
    for q,x in t['T03']['prime_label_joint_order_bridge']['by_q'].items():
        y=crt['census'][q];need(x['slope_counts']==y['counts'] and x['primes_q_div_e_p']==y['e_p_div_q_count'] and x['primes_q_div_p_minus_1']==y['p_minus_1_div_q_count'],'slope census')
    roots=j('roots/reconcile.json')
    for k,y in zip(['specialization_78_partition','exceptions_8_partition'],roots['partitions']):
        x=t['T04'][k];need((x['total'],x['proven_inconsistent_count'],x['genuine_local_cover_count'],x['undecided_count'])==(y['total'],y['eliminated'],y['covers'],y['undecided']),'T04 partition')
        need(len(set(x['all_keys']))==len(x['all_keys'])==y['total'],'T04 unique')
        for row in x['genuine_local_cover']:
            w=row['witness'];q=row['q'];m=row['m'];A,B,C,D=(w[k] for k in 'ABCD')
            need([len(z) for z in [A,B,C,D]]==row['shape'],'witness size')
            need(all(len(set(z))==len(z) for z in [A,B,C,D]),'witness uniqueness')
            need(all((a+b)%q in C or (a+m*b)%q in D for a in A for b in B),'witness cover')
    m6=j('m6_ap/m6_alternate.json');x=t['T05']['m6_bounds']['width_128_models']['council_multi_atom_cofactor']
    need(x['K_min']==m6['K_min']==2136 and x['deficit_at_K_minus_1']==m6['deficit_at_2135'],'M6')
    ap=j('m6_ap/independent_symbolic.json')['rows']
    for n,k in [(1,'ap_single_residue'),(2,'ap_two_residue_extension')]:
        rows=[z for z in ap if z['nr']==n];x=t['T05'][k]
        need(tuple(sum(z[a] for z in rows) for a in ('configs','necessary','covers'))==(x['configs_tested'],x['necessary_consistent'],x['full_covers']),'AP totals')
    c=t['T06']['counts'];cp=j('canonical/reconciled.json')
    need(cp['certificate_peer']['residuals']==c['t03_certified_residuals'] and cp['certificate_peer']['primes']==c['t03_distinct_primes'] and cp['certificate_peer']['cert_nodes']==c['t03_cert_nodes'],'T06 certs')
    need(cp['independent_direct_rank']['M3_unique_legal_rank_drop_roots']==c['t03_finite_roots_eliminated'] and cp['independent_direct_rank']['M2_rank_distribution']['2']==c['t04_exhaustive_keys'],'T06 ranks')
    pr=j('provenance/independent_provenance.json'); x=t['T07']['ge100_census']; y=pr['ge100']
    need((x['total_targets'],x['prime_occurrences'],x['distinct_prime_order_pairs'],x['distinct_order_values_e'],x['census_sha256'])==(y['public_ids'],y['occurrences'],y['distinct_prime_order_pairs'],y['distinct_order_values_e'],y['census_digest']),'T07 counts')
    join=pr['pilot_and_batch10_ID_join'];need(join['remaining']==544 and set(join['pilot_ids']+join['batch10_ids'])==set(byL),'T07 cross-track ID join')
    out={'status':'PASS','checks_by_track':expect,'live_check_total':121,'pin_bytes_reconciled':664,'ge100_full_reports_reconciled':13,'crt_pairs_reconciled':6,'local_cover_witnesses_checked':8,'negative_counts_separate':{'archive':17,'mocks':152,'cert_schema':24},'scope':'Cross-reconciliation of actual live result and independent evidence; not global theorem or release.'}
    args.out.write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__': main()
