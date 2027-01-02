#!/usr/bin/env python3
"""Review-only consistency checks on actual local mathematical reports.
Not an alternate proof checker; the root and overlap specialists independently check mathematical assumptions.
"""
import json
import math
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

def require(condition, message):
    if not condition:
        raise ValueError(message)

def rat(d):
    n, m = int(d['numerator']), int(d['denominator'])
    f = Fraction(n, m)
    require(d['fraction'] == f'{f.numerator}/{f.denominator}' and n == f.numerator and m == f.denominator, 'fraction representation mismatch')
    return f

def load(path):
    return json.loads(Path(path).read_text())

def key(r):
    return tuple(r['shape']), r['q'], r['m']

def verify_partition(part):
    all_keys = []
    for label in ('proven_inconsistent', 'genuine_local_cover', 'undecided'):
        records = part[label]
        require(len(records) == part[label+'_count'], f'{label} count mismatch')
        all_keys.extend(map(key, records))
    require(len(set(all_keys)) == len(all_keys) == part['total'], 'duplicate or missing partition keys')
    require(dict(Counter(str(r['eliminated_at_w']) for r in part['proven_inconsistent'])) == part['proven_inconsistent_by_weight'], 'weight count mismatch')
    for row in part['genuine_local_cover']:
        q, m = row['q'], row['m']
        w = row['witness']
        A, B, C, D = [w[x] for x in 'ABCD']
        require([len(set(S)) for S in (A,B,C,D)] == row['shape'], 'witness cardinality mismatch')
        require(all(0 <= x < q for S in (A,B,C,D) for x in S), 'witness residue outside field')
        missed = sum((a+b)%q not in C and (a+m*b)%q not in D for a in A for b in B)
        require(missed == w['uncovered_pairs'] == 0 and w['pairs_total'] == len(A)*len(B), 'cover witness failure')
    return len(all_keys)

def check_t01(r):
    n = verify_partition(r['specialization_78_partition'])
    n2 = verify_partition(r['exceptions_8_partition'])
    dedup = r['dedup_8_vs_176']
    overlap_keys = set(map(key, dedup['overlap']))
    ex8 = r['exceptions_8_partition']
    ex_keys = {key(row) for label in ('proven_inconsistent','genuine_local_cover','undecided') for row in ex8[label]}
    require(len(overlap_keys) == dedup['overlap_count'] and overlap_keys == ex_keys,'W4/W6 overlap keys mismatch')
    return {'specialization_78':n,'exception_8':n2,'explicit_witnesses':sum(r[p]['genuine_local_cover_count'] for p in ('specialization_78_partition','exceptions_8_partition'))}

def check_t03(r):
    ans={}
    for shard,p in sorted(r['overlap_pilots'].items()):
        add = rat(p['additive_sum'])
        require(rat(p['additive_excess_over_1']) == add-1,'additive excess mismatch')
        L = p['L']
        divs={d for x in range(1,math.isqrt(L)+1) if L%x==0 for d in (x,L//x)}
        tail_terms=[Fraction((d-1)//24,d) for d in divs if d>=25]
        tail=sum(tail_terms,Fraction(0))
        tail_obj=p['certified_omitted_tail']
        require(tail_obj['divisor_count_total']==len(divs) and tail_obj['divisor_count_ge25']==len(tail_terms),'divisor tally mismatch')
        require(tail==rat(tail_obj['certified_all_divisor_tail_bound']) and max(tail_terms)==rat(tail_obj['max_single_divisor_tail_bound']),'tail mismatch')
        totals={}
        for kind, field in [('coprime','coprime_order_baseline'),('crt','exact_2d_crt_pilot')]:
            z=p[field]; seen=set(); charge=Fraction(0)
            for pair in z['matched_pairs']:
                a,b=pair['p'],pair['q']; ea,eb=pair['e_p'],pair['e_q']
                require(a!=b and not ({a,b}&seen),'non-disjoint matching')
                seen.update((a,b)); require(L%ea==L%eb==0,'order does not divide L')
                den = ea*eb
                if kind=='crt':
                    require(pair['subgroup_size']==pair['product_orders']==den,'full-product pair mismatch')
                else:
                    require(math.gcd(ea,eb)==1,'non-coprime baseline pair')
                overlap=Fraction(pair['overlap'])
                require(overlap==Fraction(1,den),'overlap arithmetic mismatch')
                charge+=overlap
            require(len(z['matched_pairs'])==z['disjoint_matching_size'],'matching size mismatch')
            require(charge==rat(z['pairwise_overlap_charge']),'charge mismatch')
            net=add-charge
            require(net==rat(z['known_only_net_upper_bound']) and net-1==rat(z['known_only_margin_minus_1']) and z['known_only_below_1'] is (net<1),'known-only net mismatch')
            full=net+tail
            full_obj=p['net_corrected_upper_bound_with_certified_tail']
            require(full==rat(full_obj[kind+'_net_upper_bound']) and full-1==rat(full_obj[kind+'_margin_minus_1']) and full_obj[kind+'_strictly_below_1'] is (full<1),'full bound mismatch')
            totals[kind]={'known':str(net),'full':str(full),'matched_pairs':len(z['matched_pairs'])}
        require(p['non_coverability_proved'] is False and p['verdict'].startswith('HOLD:') and not p['net_corrected_upper_bound_with_certified_tail']['crt_strictly_below_1'],'incorrect release conclusion')
        ans[shard]=totals
    return ans

def check_t02(r):
    i=r['integer_cover']; A,B,C,D=[i[c] for c in 'ABCD']
    counts=Counter()
    for a in A:
        for b in B:
            u=a+b in C; v=a-b in D
            counts['both' if u and v else 'sum_only' if u else 'diff_only' if v else 'uncovered']+=1
    counts['total']=len(A)*len(B); counts['uncovered']+=0
    require(dict(counts)==i['pair_counts'],'integer cover counts mismatch')
    q2=r['q2_nonsingleton_lifting']; multiplicities=q2['forced_D_multiplicities_under_singleton_ABC']
    require(sum(multiplicities.values())==q2['forced_D_total_lifts']==16,'D multiplicity mismatch')
    require(q2['forced_D_extra_slots_min']==16-len(D) and q2['total_output_slots_with_singleton_ABC_and_nonzero_t']==len(C)+16,'slot arithmetic mismatch')
    return {'pair_counts':dict(counts),'D_multiplicities':multiplicities}

if __name__=='__main__':
    a,b,c=sys.argv[1:]
    result={'T01':check_t01(load(a)),'T03':check_t03(load(b)),'T02':check_t02(load(c)),'status':'PASS','scope':'report consistency, not proof completeness'}
    print(json.dumps(result, indent=2,sort_keys=True))
