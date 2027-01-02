"""Check independent row census, compare all original T07 rows, and certify small residual primes."""
import json,math,sys,subprocess
from pathlib import Path
from fractions import Fraction
repo,original,independent=sys.argv[1:]
keys=list(map(int,subprocess.check_output(
    [sys.executable,'-B','-O',str(Path(__file__).with_name('public_gap_keys.py')),repo],text=True).split()))
r=json.loads(Path(independent).read_text())
old=json.loads(Path(original).read_text())
def need(ok,msg):
    if not ok: raise RuntimeError(msg)
actual={x['L']:x for x in r}
need(len(actual)==len(r) and sorted(actual)==keys, 'independent census missing, duplicate or extra key')
old_rows=old['periods']
need([x['L'] for x in old_rows]==keys[:25],'source keys mismatch')
fields=['G_bits','divisor_bins','known_primes','qS','qR','qTot','margin','closed']
for x in old_rows:
    for f in fields:
        need(actual[x['L']][f]==x[f],('source mismatch',x['L'],f))
certificate=[]
for L in keys:
    x=actual[L]
    need(x['closed'] and Fraction(x['qTot'])<1 and Fraction(x['margin'])==1-Fraction(x['qTot']),('not closed',L))
    for b in x['unknown_bins']:
        p=int(b['prime_power_product']); e=b['e']
        # Trial division certifies the full bin product if small and prime.
        is_prime=p<10**10 and p>1 and not any(p%d==0 for d in range(2,math.isqrt(p)+1))
        if is_prime:
            need(pow(2,e,p)==pow(3,e,p)==1,('bad order',L,p))
            for d in range(2,math.isqrt(e)+1):
                if e%d==0:
                    need(not (pow(2,d,p)==pow(3,d,p)==1),'smaller order')
                    need(not (pow(2,e//d,p)==pow(3,e//d,p)==1),'smaller order')
            if e>1: need(not (pow(2,1,p)==pow(3,1,p)==1),'order 1')
            need(b['cap']==1 and p>22000000 and L%e==0,('bad residual bound',L,p))
        certificate.append({'L':L,'p_power_product':p,'e':e,'cap':b['cap'],'trial_prime_verified':is_prime})
max_q=max(r,key=lambda x:Fraction(x['qTot']))
print(json.dumps({'public_gap_numerically_closed':len(r),'historical_gap_original_artifacts_still_missing':85,
    'source_comparison_count':len(old_rows),'source_mismatches':0,'known_prime_occurrences':sum(x['known_primes'] for x in r),
    'total_divisor_bins':sum(x['divisor_bins'] for x in r),'residual_bins':len(certificate),
    'residual_cap':sum(x['cap'] for x in certificate),'residual_prime_products_certified':sum(x['trial_prime_verified'] for x in certificate),
    'worst_L':max_q['L'],'worst_qTot':max_q['qTot'],'worst_margin':max_q['margin'],'residual_certificates':certificate},indent=2))
