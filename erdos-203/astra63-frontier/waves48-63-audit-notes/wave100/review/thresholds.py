#!/usr/bin/env python3
"""Scoped grid-size sweep for fixed-period complete-pool fan upper bounds.
Imports independent fan_python.py; tests a finite ascending grid, does NOT prove
the minimal n over all integer sizes, shapes, or tree decompositions.
"""
import json,sys
from fan_python import factor_period,fan

cases = {
 65520: {2:1200,3:800,4:600},
 55440: {2:1600,3:1000,4:800}
}
allresults=[]
for period in (65520,55440):
    _,factors=factor_period(period)
    for width in (2,3,4):
        prev=[]
        centers=(5,7,11,13)[:width]
        stop=cases[period][width]
        for n in range(400,stop+1,25):
            r=fan(period,n,centers,factors)
            prev.append({k:r[k] for k in ['period','n','centers','H','H_minus_n','fan_upper','min_cost','gap','strict_unsat','assignments']})
            if r['strict_unsat']:
                # Scan all integers in final 25-point bracket.
                refined=[]
                for n2 in range(max(400,n-24),n):
                    r2=fan(period,n2,centers,factors)
                    refined.append({k:r2[k] for k in ['period','n','centers','H','H_minus_n','fan_upper','min_cost','gap','strict_unsat','assignments']})
                    if r2['strict_unsat']:
                        r=r2
                        break
                data={'period':period,'width':width,'coarse_trials':prev,'refined_trials':refined,'winner':r,'original_n':stop}
                allresults.append(data)
                print(json.dumps(data,sort_keys=True),file=sys.stderr,flush=True)
                break
        else:
            raise RuntimeError('Expected original result not found')
print(json.dumps({'scope':'first passing size on tested grid and final ascending bracket only','rows':allresults},sort_keys=True,indent=2))
