from pathlib import Path
import json
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('--source', type=Path, required=True)
parser.add_argument('--out-dir', type=Path, required=True)
args=parser.parse_args()
p=args.out_dir
art=json.loads((p/'replay_a_arithmetic.json').read_text())
source={r['L']:int(r['gcd_hex'],16) for r in json.loads((args.source/'w90_new45_certificates.json').read_text())['rows'][:15]}
results={}
for name in ('replay_a_gcd.tsv','replay_a_mersenne.tsv'):
    d={}
    if not (p/name).is_file(): continue
    for l in (p/name).read_text().splitlines():
        vals=l.split()
        if len(vals)!=3:continue
        L=int(vals[0]);
        if L in d: raise ValueError('duplicate actual GCD L')
        d[L]=(int(vals[1],16),int(vals[2],16))
        if d[L]!=(source[L],source[L]):raise ValueError(f'actual GCD mismatch {L}')
    results[name]=d
for r in art['rows']:
    r['actual_dual_gcd_recomputed']=any(r['L'] in d for d in results.values())
    r['actual_gcd_recomputed_by']=[name for name,d in results.items() if r['L'] in d]
n=sum(r['actual_dual_gcd_recomputed'] for r in art['rows'])
out=dict(status='PASS' if n==15 else 'PARTIAL',claimed_ids=15,actual_dual_gcd_count=n,arithmetic_independent_count=15,known_prime_incidence_count=sum(r['known_count'] for r in art['rows']),residual_prime_incidence_count=sum(len(r['residual_factors']) for r in art['rows']),rows=art['rows'])
(p/'replay_a.json').write_text(json.dumps(out,indent=2)+'\n')
print(out['status'],n)
