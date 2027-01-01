#!/usr/bin/env python3
"""Compare pinned W101 and W102 finite ledgers; exact divisor and order scope."""
import json, math, sys, re
from pathlib import Path
from functools import lru_cache
from collections import Counter

def read(path): return json.loads(Path(path).read_text())
def check(c,msg):
    if not c: raise ValueError(msg)
@lru_cache(maxsize=None)
def factor(n):
    fac={}
    d=2
    while d*d<=n:
        while n%d==0:
            fac[d]=fac.get(d,0)+1
            n//=d
        d=3 if d==2 else d+2
    if n>1: fac[n]=fac.get(n,0)+1
    return fac

def divisors(n):
    out={1}
    for p,v in factor(n).items():
        out={x*p**i for x in out for i in range(v+1)}
    return out
@lru_cache(maxsize=None)
def joint_order(p):
    def order(a):
        d=p-1
        for q in factor(d):
            while d%q==0 and pow(a,d//q,p)==1: d//=q
        check(pow(a,d,p)==1 and all(pow(a,d//q,p)!=1 for q in factor(d)),f'order {a},{p}')
        return d
    return math.lcm(order(2),order(3))

def main():
    if len(sys.argv)!=4: raise ValueError('usage: check_novelty.py W102_INPUT_DIR PRIOR_REPO OUT_JSON')
    inp,rep,out=map(Path,sys.argv[1:])
    base=rep/'erdos-203/astra63-frontier/waves48-63-audit-notes'
    w=read(inp/'w102_beyond_ge100_hard_certificates.json')['certificates']
    r=read(inp/'w102_n17_n19_factorization_register.json')['records']
    prior=read(base/'wave101/review/finite_ge100_register.json')
    ids=[x['L'] for x in w]; reg=[x['L'] for x in r]; canon=prior['canonical_ids']
    check(len(ids)==len(set(ids))==32 and len(canon)==len(set(canon))==557,'unique candidate/canonical counts')
    check(set(prior['prior_ids']).isdisjoint(prior['new_ids']) and set(prior['prior_ids'])|set(prior['new_ids'])==set(canon),'W101 register')
    fam=lambda t:set().union(*(divisors(x) for x in t))
    candf,canf,n17f,n19f,w100f=fam(ids),fam(canon),divisors(12252240),divisors(232792560),fam([55440,65520])
    priorf=canf|n17f|n19f|w100f
    p19=read(rep/'erdos-203/r-primary/period19_data.json')
    old17={int(a):int(b) for a,b in re.findall(r'⟨(\d+), (\d+), \d+, \d+, \d+⟩', (rep/'erdos-203/period-12252240/Period17.lean').read_text())}
    old19={x['p']:x['v'] for x in p19['rows19']}
    newreg={x['L']:{d['p']:d['v'] for d in x['factorization']} for x in r}
    check(len(old17)==192 and len(old19)==322,'named prior sizes')
    check(old17==newreg[12252240] and old19==newreg[232792560],'N17/N19 exact factor pair agreement')
    results=[]
    for row in w:
        L=row['L']; ps=[x['p'] for x in row['factors']];check(len(ps)==len(set(ps))==row['prime_count'],'distinct primes')
        es=[joint_order(p) for p in ps];check(all(L%e==0 for e in es),'joint order divides L')
        results.append({'L':L,'pool':len(ps),'max_e':max(es),'largest_prime_order_factor':max(max(factor(e),default=1) for e in es),'order_cap35000':max(es)<=35000,'order_cap100000_smooth53':max(es)<=100000 and all(max(factor(e),default=1)<=53 for e in es)})
    d={'W102_ids':ids,'W101_count':len(canon),'W102_count':len(ids),'W101_W102_exact_overlap':sorted(set(ids)&set(canon)),'W102_divides_W101':[(a,b) for a in ids for b in canon if b%a==0], 'W101_divides_W102':[(a,b) for a in canon for b in ids if b%a==0], 'W102_internal_divisor_pairs':[(a,b) for a in ids for b in ids if a<b and b%a==0], 'W102_named_prior_divisor_overlaps':[(a,b) for a in ids for b in (55440,65520,12252240,232792560) if b%a==0], 'W102_16_register_exact_overlap':sorted(set(ids)&set(reg)), 'W102_16_register_divisor_pairs':[(a,b) for a in ids for b in reg if a!=b and (a%b==0 or b%a==0)], 'register_divides_N19':[x for x in reg if 232792560%x==0], 'divisor_family_sizes':{'W101':len(canf),'W102':len(candf),'W102_also_W101':len(candf&canf),'W102_also_N17':len(candf&n17f),'W102_also_N19':len(candf&n19f),'W102_also_W100':len(candf&w100f),'W102_also_any_listed_prior':len(candf&priorf),'W102_only_vs_listed_prior':len(candf-priorf),'W102_aggregate_family_count':sum(len(divisors(x)) for x in ids)}, 'min_pool':min(x['pool'] for x in results),'max_pool':max(x['pool'] for x in results),'all_below_cardinality_1200':all(x['pool']<1200 for x in results), 'prior_N17_factor_pairs_match':len(old17),'prior_N19_factor_pairs_match':len(old19),'prior_N19_bound_fraction':p19['our19'],'prior_N17_bound_fraction':p19['our17'],'order_cap35000_ids':[x['L'] for x in results if x['order_cap35000']],'order_cap100000_smooth53_ids':[x['L'] for x in results if x['order_cap100000_smooth53']], 'per_period_order_scope':results}
    out.write_text(json.dumps(d,indent=2)+'\n');print(json.dumps({k:v for k,v in d.items() if k not in ['W102_ids','per_period_order_scope']},indent=2))
if __name__=='__main__':main()
