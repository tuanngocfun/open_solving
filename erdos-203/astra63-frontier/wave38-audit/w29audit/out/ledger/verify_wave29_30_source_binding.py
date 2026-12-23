#!/usr/bin/env python3
"""Independent archived-output consumer; NOT a proof or producer regeneration.
Usage: python3 -B -O verify_wave29_30_source_binding.py --current /path/w29audit --prior /path/w28audit
Strictly pinned source bytes and exact integer/fraction arithmetic. No source exec.
"""
import argparse, hashlib, json, re
from pathlib import Path
from math import isqrt
from fractions import Fraction as F
from decimal import Decimal
S = 10**24
BANDS = [(5,7),(11,23),(29,97),(101,241),(251,499),(503,1999),(2003,15173)]
PINS = {
'Wave29/wave29_master_ledger.json':'4341cfc52d48adc4cc3cff74cca4e531dcd12eb78387c8a2d38d75c649ccdb80',
'Wave30/wave30_master_ledger.json':'fea38a7723e401a3f8f393b5debf9b45f124112207cbe2d07a79f54bfcd071ec',
'Wave29/scripts/w29_s5_heavy16_consolidated.json':'6e3f8f164770f465290804b82f2b4aa07abe7b50bbbd6f37b5671cc853110a81',
'Wave29/scripts/reprice_w29_s2_q101_250_results.json':'a9459fd5ca828bb14ad90c83cd610e93c13ec32c27f1e018d7e86bddc9dd303e',
'Wave29/scripts/w29_s3_full42_results.json':'b3a9bba11fc8ce0a863e29c7b55f5e16e3080cca4be7194339ba726ec7b51acc',
'Wave30/track2_prefix/w30_s3_results_100m.json':'c6205c5a684939e6c459bd6491a248e9557758efd89dd3f99e0dcba14ca94ba1',
'Wave30/track2_prefix/w30_s4_results.json':'155599f5171e450733b06285b1dcc177a7de136aba0d927cbce60dd31bb55638',
'Wave30/track2_prefix/w30_s5_tail_sieve_ext.json':'f011e1191551f356fc4f144a5044c1d725afc989db53bf5cac9efc9c9cd6fd79',
'Wave30/track3_tail_dft/w30_s9_cross_upper_tighten_results.json':'446115339571cadda903ef4dbb35d2a834d2c022c96d4a8134f1b21138f476b2',
'prior/bundles/wave23/W23C-02_rhomap_sweep/w23c02_lp_rhomap_and_deg3_results.json':'869fe12703a4a512ff76451677b5347e4b0d55ce323455d42543e211fa915063',
'prior/bundles/wave24/w24c01_head_dft_2000_6000_results.json':'c871a25d6837f37f562cfe267f2ab5700ceac32ada37b69d07606f81562bfb14',
'prior/bundles/wave24/w24c02_head_dft_6000_15187_results.json':'322ede6e35cee68615665ce2c0e29d8c174a6b7b1f1cd6876379dfec690612b6',
'prior/deliver/expanded_review/q11_correct_joint_reprice.log':'03471e9263474a769a2dd09a67ffab86f7bbcfd25d48fe21206f601d4f0db671',
'prior/deliver/expanded_review/head_correct_joint_reprice.log':'6ea95a59fdeb89065ba5c885a68429f9a153f9bfae67038bd344cba44e09e0dd',
}

def need(c,m):
    if not c: raise ValueError(m)
def pairs(ps):
    out={}
    for k,v in ps:
        need(k not in out, 'duplicate JSON key: '+k); out[k]=v
    return out
def bad(s): raise ValueError('invalid JSON constant: '+s)
def load(s): return json.loads(s,object_pairs_hook=pairs,parse_float=Decimal,parse_constant=bad)
def I(x):
    need(type(x) is int or (type(x) is str and re.fullmatch(r'0|-?[1-9][0-9]*',x)), f'not canonical integer: {x!r}')
    return int(x)
def N(x):
    n=I(x); need(n>=0,'negative charge'); return n
def ceil(f): return -(-f.numerator//f.denominator)
def prime(p): return p>=2 and all(p%d for d in range(2,isqrt(p)+1))
def qs(a,b):return [q for q in range(a,b+1) if prime(q)]
def rowkeys(rows,a,b):
    keys=[I(r['q']) for r in rows]; need(keys==qs(a,b),f'prime row identity mismatch {a}:{b}')
    return {I(r['q']):r for r in rows}
def sf(rows,k):return sum(N(r[k]) for r in rows)
def eq(a,b,msg):need(a==b,msg+f': {a!r} != {b!r}')

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--current',type=Path,required=True)
    p.add_argument('--prior',type=Path,required=True)
    a=p.parse_args()
    def read(name):
        path=(a.prior / name.removeprefix('prior/')) if name.startswith('prior/') else a.current / name
        content=path.read_bytes(); eq(hashlib.sha256(content).hexdigest(),PINS[name],'source pin '+name)
        return content.decode('utf-8')
    def j(name):return load(read(name))
    w29=j('Wave29/wave29_master_ledger.json'); w30=j('Wave30/wave30_master_ledger.json')
    eq(N(w29['scale_S']),S,'W29 scale');eq(N(w30['scale_S']),S,'W30 scale')
    l29=w29['tier_d_wave29_same_law_ledger']['bands'];l30=w30['bands']
    eq(len(l29),7,'W29 band count'); eq(len(l30),7,'W30 band count')
    all_q=[]
    for (a1,b1),x,y in zip(BANDS,l29,l30):
        ps=qs(a1,b1); all_q.extend(ps)
        eq(x['range'],[a1,b1],'W29 interval');eq(y['band'],f'[{a1}, {b1}]','W30 interval')
        eq(N(x['prime_count']),len(ps),'W29 interval count');eq(N(y['prime_count']),len(ps),'W30 interval count')
        eq(N(x['w29_S']),N(y['w29_baseline_S']),'W29/30 baseline')
        eq(N(y['w29_baseline_S'])+I(y['w30_delta_S']),N(y['w30_value_S']),'W30 band arithmetic')
    eq(all_q,qs(5,15186),'exact prime partition');eq(len(all_q),1770,'total q count');need(prime(15187),'suffix start not prime')
    base=j('prior/bundles/wave23/W23C-02_rhomap_sweep/w23c02_lp_rhomap_and_deg3_results.json')['part3_tightened_lp_sweep']['table'][0]
    eq(base["delta"],"3/20","joint delta");eq(ceil(F(base['rhomap_ON']['total_exact'])*S),N(l29[0]['w29_S']),'joint q5,7 archived fraction')
    head=[load(line) for f in ('q11_correct_joint_reprice','head_correct_joint_reprice') for line in read('prior/deliver/expanded_review/'+f+'.log').splitlines() if line.startswith('{')]
    eq(sorted(I(r['q']) for r in head),qs(11,23),'head q coverage')
    eq(sf(head,'new_charge_S'),N(l29[1]['w29_S']),'correct head sources')
    h=j('Wave29/scripts/w29_s5_heavy16_consolidated.json')['rows']; hh=rowkeys(h,29,97)
    eq(sf(h,'w24_baseline_S'),N(l29[2]['w24_S']),'Heavy16 W24')
    for r in h:
        q=I(r["q"])
        eq(N(r['raw_modelb_S'])-N(r['omitted_charge_save_S']),N(r['post_omitted_S']),'heavy omitted')
        eq(N(r['post_omitted_S'])-N(r['tail_sieve_charge_save_S']),N(r['post_omitted_plus_ts_S']),'heavy sieve')
        eq(N(r['omitted_m2_large_d_S'])+N(r['omitted_m2_base_trunc_S']),N(r['omitted_m2_total_S']),'heavy omitted M2')
        need(N(r['tail_rem_S'])>=N(r['omitted_m2_total_S'])+N(r['tail_sieve_m2_S']),'old tail negative')
    eq(sf(h,'post_omitted_plus_ts_S'),N(l29[2]['w29_S']),'Heavy16 W29')
    tb=w29['tier_b_repaired_prefix_q_le_97']
    for k,v in [('q5_7_inherited_w23c02_S',N(l29[0]['w29_S'])),('q11_23_repaired_row_support_S',N(l29[1]['w29_S'])),('q29_97_raw_modelb_S',sf(h,'raw_modelb_S')),('q29_97_omitted_positive_save_S',sf(h,'omitted_charge_save_S')),('q29_tail_sieve_100m_200m_save_S',sf(h,'tail_sieve_charge_save_S')),('q29_97_net_S',N(l29[2]['w29_S']))]:eq(N(tb[k]),v,'prefix source '+k)
    s3=j('Wave30/track2_prefix/w30_s3_results_100m.json')['run']['stages'];s4=j('Wave30/track2_prefix/w30_s4_results.json')['cutoff_100m']['results']
    eq(list(map(int,s3)),qs(29,43),'S3 q coverage');eq(list(map(int,s4)),qs(47,97),'S4 q coverage')
    no_ref=[]; geo=0
    for q in qs(29,97):
        x=(s3 if q<=43 else s4)[str(q)];eq(N(x['cutoff']),100000000,'geometry cutoff')
        C,D=F(x['C']),F(x['D']);need(0<=D<=C/2,'invalid geometry coefficient')
        cross=N(x['cross_unit_hi_S']); off=N(x['off_mb_hi_S']);need(cross<=off,'invalid cross mass')
        eq(N(x['saving_floor_S']), (F(q*q,2)*D*cross).__floor__(),'geometry savings floor')
        eq(F(x['saving_exact_fraction']), F(q*q,2*S)*D*cross,'geometry savings fraction')
        geo+=N(x['saving_floor_S'])
        if q<=43:need(x['parity']['pass'] is True and x['parity']['off_mb_hi_S_match'] is True,'S3 parity')
        else:
            need(x['census_parity_verified'] is True,'S4 census parity')
            if x['off_mb_parity_verified'] is not True:no_ref.append(q)
    tail=j('Wave30/track2_prefix/w30_s5_tail_sieve_ext.json')['rows']; tt=rowkeys(tail,29,97)
    newtail=0
    for q,r in tt.items():
        eq(N(r['L']),100000000,'tail L');eq(N(r['U']),200000000,'tail U')
        eq(N(r['B0'])+N(r['B1']),N(r['bad_tail']),'B0+B1')
        eq(N(r['tail_rem_orig_S']),N(hh[q]['tail_rem_S']),'tail old')
        eq(N(r['omitted_m2_total_S']),N(hh[q]['omitted_m2_total_S']),'tail omitted')
        eq(N(r['tail_rem_orig_S'])-N(r['omitted_m2_total_S']),N(r['tail_rem_after_omitted_S']),'tail prev remainder')
        eq(N(r['tail_rem_after_omitted_S'])-N(r['gain_M2_S']),N(r['tail_rem_after_omitted_and_ts_S']),'tail remainder')
        eq(N(r['charge_save_S']),(F(q*q,2)*F((s3 if q<=43 else s4)[str(q)]['C'])*N(r['gain_M2_S'])).__floor__(),'tail charge floor')
        if q==29:eq(N(r['charge_save_S']),N(hh[q]['tail_sieve_charge_save_S']),'q29 already counted')
        else:newtail+=N(r['charge_save_S'])
    delta=l30[2]['w30_delta_breakdown_S']
    eq(I(delta['W30_S3_q29_43_transverse_100M_sum_floor']),-sf(list(s3.values()),'saving_floor_S'),'S3 sum')
    eq(I(delta['W30_S4_q47_97_transverse_100M_sum_floor']),-sf(list(s4.values()),'saving_floor_S'),'S4 sum')
    eq(I(delta['W30_S5_q31_97_trial_sieve_100M_200M']),-newtail,'S5 sum')
    eq(N(l29[2]['w29_S'])-geo-newtail,N(l30[2]['w30_value_S']),'Heavy16 W30')
    r2=j('Wave29/scripts/reprice_w29_s2_q101_250_results.json')['rows']; rr2=rowkeys(r2,101,241)
    eq(sf(r2,'reprice_S'),N(l29[3]['w29_S']),'101–241 W29')
    eq(sf(r2,'w24_S'),N(l29[3]['w24_S']),'101–241 W24')
    r3=j('Wave29/scripts/w29_s3_full42_results.json')['rows'];rr3=rowkeys(r3,251,499)
    eq(sf(r3,'sel_30_cross_S'),N(l29[4]['w29_S']),'251–499 W29')
    eq(sf(r3,'w24_baseline_S'),N(l29[4]['w24_S']),'251–499 W24')
    s9=j('Wave30/track3_tail_dft/w30_s9_cross_upper_tighten_results.json')
    z1=rowkeys(s9['rows_w27b04'],211,241);z2=rowkeys(s9['rows_w28c'],251,499);z3=rowkeys(s9['rows_w24a03'],503,1999)
    bad_fallback=[]
    for q,r in z1.items():
        eq(N(r['w29_s2_1720_S']),N(rr2[q]['reprice_S']),'W29/S9 211–241 source')
        eq(N(r['new_sel_S']),min(N(r['w24_S']),N(r['new_raw_S'])),'S9 min selection')
        if N(r['new_raw_S'])>N(r['new_sel_S']):bad_fallback.append((q,N(r['new_raw_S'])-N(r['new_sel_S'])))
    eq(sf([r for q,r in rr2.items() if q<=199],'reprice_S')+sf(list(z1.values()),'new_sel_S'),N(l30[3]['w30_value_S']),'101–241 W30')
    for q,r in z2.items():
        old=rr3[q]
        eq(N(r['sel_30_cross_S']),N(old['sel_30_cross_S']),'251–499 parity')
        eq(N(r['cross_ub30_S']),N(old['cross_ub30_S']),'251–499 correction parity')
        if N(old['raw_30_cross_S'])>N(old['sel_30_cross_S']):bad_fallback.append((q,N(old['raw_30_cross_S'])-N(old['sel_30_cross_S'])))
    eq(sf(list(z2.values()),'sel_30_cross_S'),N(l30[4]['w30_value_S']),'251–499 W30')
    for q,r in z3.items():
        eq(N(r['new_sel_S']),min(N(r['stg_cross_S']),N(r['w19a03_dir_S'])),'503–1999 S9 selection')
    eq(sf(list(z3.values()),'w29_s4_min_S'),N(l29[5]['w29_S']),'503–1999 W29 archived rows')
    eq(sf(list(z3.values()),'new_sel_S'),N(l30[5]['w30_value_S']),'503–1999 W30')
    c1=j('prior/bundles/wave24/w24c01_head_dft_2000_6000_results.json')['rows_2000_6000']
    c2=j('prior/bundles/wave24/w24c02_head_dft_6000_15187_results.json')['rows_6000_15187']
    rowkeys(c1,2003,5987);rowkeys(c2,6007,15173)
    eq(sf(c1,'modelb_stg_fin_hi_S')+sf(c2,'w24c02_stg_fin_hi_S'),N(l29[6]['w29_S']),'2003–15173 DFT archived outputs')
    eq(N(l29[6]['w29_S']),N(l30[6]['w30_value_S']),'DFT unchanged')
    t29=w29['tier_d_wave29_same_law_ledger'];t30=w30['totals'];f29=sf(l29,'w29_S');f30=sf(l30,'w30_value_S')
    eq(f29,N(t29['w29_finite_1770_S']),'W29 finite')
    eq(f30,N(t30['w30_finite_1770_S']),'W30 finite')
    p29=sf(l29[:3],'w29_S');p30=sf(l30[:3],'w30_value_S')
    eq(p29,N(tb['prefix_total_S']),'W29 detached prefix check')
    eq(p30,N(t30['w30_prefix_q_le_97_S5_plus_S3_S4_S']),'W30 prefix')
    suf=N(t29['w24_suffix_ge_15187_S']);suf2=N(t30['w30_suffix_15187_inf_prefix1009_S'])
    eq(f29+suf,N(t29['w29_global_with_w24_suffix_S']),'W29 global')
    eq(f30+suf,N(t30['w30_global_conservative_S']),'W30 global')
    eq(f30+suf2,N(t30['w30_global_tightened_suffix_S']),'W30 alternate global')
    print('PINNED ARCHIVED OUTPUT BINDING PASS; NOT A PRODUCER REPLAY OR THEOREM')
    print('all q',len(all_q),'joint q5,7 represented as one fraction; ordinary per-q rows',len(all_q)-2)
    print('W29',f29+suf,'W30',f30+suf,'prefix',p30)
    print('S4 off_mb reference absent',no_ref)
    print('Potentially unsafe W24 fallbacks (q, add-back):',bad_fallback)
    add=sum(v for _,v in bad_fallback)
    print('Repaired raw-choice arithmetic only: global conventional',f30+suf+add,'alternate suffix',f30+suf2+add)
    print('No S3/S4 geometry credit: prefix',p30+geo)
    print('No S4 lacking-reference credit: prefix',p30+sum(N(s4[str(q)]['saving_floor_S']) for q in no_ref))
    print('HOLD: inherited mathematical laws, cross bounds, complete producer regenerations, suffix source replay')
if __name__=='__main__':
    main()
