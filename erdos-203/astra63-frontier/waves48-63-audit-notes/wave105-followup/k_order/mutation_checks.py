#!/usr/bin/env python3
"""Targeted ledger negative controls; no bare asserts (works under -O)."""
from pathlib import Path
from copy import deepcopy
import json
from verify_ledger import verify


def drop_factor(j): j['gcd_records'][647]['factors'].pop()
def drop_record(j): j['gcd_records'].pop(500)
def duplicate_factor(j): j['gcd_records'][647]['factors'].append(j['gcd_records'][647]['factors'][0])
def wrong_order(j): j['support'][-1][1] += 1
def drop_prime(j): j['support'].pop()
def wrong_threshold(j): j['cases'][2]['first_crossing'] += 1
def false_summary(j): j['summary'][-1]['external_counts'][0] += 1
def bool_factor(j): j['gcd_records'][647]['factors'][0][1]=True

def run():
    j=json.loads(Path(__file__).with_name('exact_joint_order.json').read_text())
    verify(j)
    outcomes=[]
    for f in (drop_factor,drop_record,duplicate_factor,wrong_order,drop_prime,wrong_threshold,false_summary,bool_factor):
        m=deepcopy(j); f(m)
        try:
            verify(m)
        except ValueError as exc:
            outcomes.append({'case':f.__name__,'status':'REJECTED','reason':str(exc)})
        else:
            raise RuntimeError(f'mutation escaped: {f.__name__}')
    return {'passed':len(outcomes),'cases':outcomes}

if __name__=='__main__':
    print(json.dumps(run(),indent=2))
