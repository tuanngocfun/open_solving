#!/usr/bin/env python3
"""Independent archive reconciliation; does not prove inherited MB envelope."""
import json
from fractions import Fraction as F
from pathlib import Path
p=Path(__file__).resolve().parents[2]
rows=[json.loads(i) for i in (p/'out/mixed_pricing/replay.log').read_text().splitlines()]
cs={r['q']:r for r in json.loads((p/'out/moments/coefficients.json').read_text())['results']}
stages=json.loads((p/'Wave30/track2_prefix/w30_s3_results_100m.json').read_text())['run']['stages']
stages.update(json.loads((p/'Wave30/track2_prefix/w30_s4_results.json').read_text())['cutoff_100m']['results'])

def need(ok,msg):
    if not ok: raise RuntimeError(msg)

g=0; exact=F(0); oldg=0
for r in rows:
    q=r['q']; c=cs[q]; s=stages[str(q)]
    A,B,C,D,E=map(F,[c[k] for k in ('A','B','C_mix','D','E_mixed')]); off,cross,mt,mix,deep=[int(r[k]) for k in ('off_mb_hi_S','cross_unit_hi_S','mixed_transverse_S','mixed_S','deep_S')]
    need(0<=mt<=mix and 0<=cross<=off and 0<=deep and cross+mix+deep<=off,'partition invalid')
    need(0<B<=A and 0<C-E<=C<=A and 0<D<=A,'rate invalid')
    gain=F(q*q,2)*((A-C)*(mix-mt)+(A-C+E)*mt+(A-B)*deep)
    old=F(q*q,2)*D*cross
    ppart=F(q*q,2)*(A*(off-cross-mix-deep)+(A-D)*cross+C*(mix-mt)+(C-E)*mt+B*deep)
    need(F(q*q,2)*A*off-ppart==gain+old,'mass accounting')
    need(gain==F(r['exact_gain_S']) and gain.__floor__()==r['new_save_floor_S'],'gain mismatch')
    need(old.__floor__()==int(s['saving_floor_S']),f'old geometry mismatch q{q}')
    need(off==int(s['off_mb_hi_S']) and cross==int(s['cross_unit_hi_S']) and int(r['cross_unit_count_ordered'])==int(s['cross_unit_count_ordered']),'old row mismatch')
    for key in ('n_gen','n_adm','n_bad','n_surv'):
        if key in s: need(int(r[key])==int(s[key]),f'parity {q}: {key}')
    g+=gain.__floor__(); exact+=gain; oldg+=old.__floor__()
    print(q, 'saved', gain.__floor__(), 'old',old.__floor__())
need(len(rows)==len(set(r['q'] for r in rows))==16 and set(r['q'] for r in rows)==set(cs),'stage set')
print('total floor',g,'exact sum floor',exact.__floor__(),'old floor',oldg)
print('prefix conservative shell',989540614768609642008072-g,'prefix optional shell',988571982516082766912271-g)
print('global after restored, conservative suffix conservative shell',2334884532334232395602148-5004238319692025788237-g)
print('global after restored, conservative suffix optional shell',2334884532334232395602148-5972870572218900884038-g)
print('global after restored, tighter suffix conservative shell',2329903150399968699869476-5004238319692025788237-g)
print('global after restored, tighter suffix optional shell',2329903150399968699869476-5972870572218900884038-g)
print('PASS archived arithmetic, CONDITIONAL on inherited envelope; no global proof')
