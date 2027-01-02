#!/usr/bin/env python3
"""Independent exact join of W85 live rows and peer certificates."""
import argparse, json, pathlib
from fractions import Fraction

def require(condition, reason):
    if not condition: raise ValueError(reason)
def load(path):
    return json.loads(path.read_text())
def rows_key(rows, key):
    out = {r[key]:r for r in rows}
    require(len(rows)==len(out),'duplicate key')
    return out

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--live',type=pathlib.Path,required=True)
    p.add_argument('--review',type=pathlib.Path,required=True)
    p.add_argument('--out',type=pathlib.Path,required=True)
    a=p.parse_args()
    t1=load(a.live/'w85_t01_live.json')
    t2=load(a.live/'w85_t02_live.json')
    i1=load(a.review/'ge100/independent.json')
    i2=load(a.review/'blocks/independent.json')
    prior=rows_key(t1['prior_25_reverification'],'L')
    batch=rows_key(t1['w85_batch10_r21_30_results'],'L')
    cert=rows_key(i1['rows'],'L')
    original=rows_key(t2['checks']['part_b_disjoint_blocks']['flipped_targets'],'L')
    cert2=rows_key(i2['source_flips_verified'],'L')
    ext=rows_key(i2['exact_pack_flips'],'L')
    require(set(batch)==set(cert),'batch ID mismatch')
    require(len(prior)==25 and len(batch)==10 and not set(prior)&set(batch),'batch overlap')
    for L,r in batch.items():
        s=cert[L]
        require(r['shard']=='S'+str(s['shard']) and r['gcd_sha256']==s['gcd_sha256'] and r['gcd_bits']==s['gcd_bits'],'independent GCD join mismatch')
        require(int(r['residual_cofactor'],16)==s['residual'] and r['known_primes_count']==s['known_count'],'known/residual join mismatch')
        for k1,k2 in [('additive_mass','additive'),('matching_charge','savings'),('tail_bound_failclosed','tail'),('exact_bound','bound')]:
            require(Fraction(r[k1])==Fraction(s[k2]),'exact rational join mismatch')
    require(set(original)==set(cert2) and len(original)==101,'source flips mismatch')
    for L,r in original.items():
        require(Fraction(r['block_net'])==Fraction(cert2[L]['net']),'block net join mismatch')
    require(len(ext)==102 and set(original)<=set(ext),'expanded witness mismatch')
    require(set(ext)-set(original)=={10137600},'expanded witness unexpected')
    require(not (set(ext)&(set(prior)|set(batch))),'screen intersects proven exclusions')
    o={'status':'PASS','prior25_batch10_disjoint':True,'new_rows_exact_join':len(batch),'source_screen_rows_exact_join':len(original),'extended_screen_count':len(ext),'new_screen_only':list(set(ext)-set(original)),'screen_vs_proven_overlap':0}
    a.out.write_text(json.dumps(o,indent=2)+'\n')
    print(o)
if __name__=='__main__':main()
