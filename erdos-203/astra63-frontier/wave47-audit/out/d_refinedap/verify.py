#!/usr/bin/env python3
import re
from pathlib import Path
from collections import Counter
here=Path(__file__).resolve().parent
tbl=list(map(int,re.search(r'\{([^{}]+)\}',(here/'log2_table.h').read_text()).group(1).split(',')))
expected=[(n**256).bit_length()-1-2048 for n in range(256,512)]
if tbl!=expected: raise SystemExit('log lower table mismatch')
if sorted(tbl)!=tbl: raise SystemExit('log lower table not monotone')
print('log lower table: 256/256 exact, monotonicity verified')
def rows(path):
    with path.open() as f:
        next(f)
        row={}
        for line in f:
            L,a,b=map(int,line.split('\t'))
            if L in row: raise SystemExit('duplicate period')
            row[L]=(a,b)
        return row
baseline=rows(here.parent/'exact_stageA'/'unclosed.tsv')
refined=rows(here/'unclosed.tsv')
if not refined.keys()<=baseline.keys(): raise SystemExit('containment failed')
for L,(old,new) in refined.items():
    if baseline[L][1]!=old or new>old or new<10**12: raise SystemExit(f'bound mismatch: {L}')
print(f'containment PASS; baseline={len(baseline)}, refined={len(refined)}, removed={len(baseline)-len(refined)}')
print('newly excluded by million: ',sorted(Counter((L-1)//10**6+1 for L in baseline.keys()-refined.keys()).items()))
new=rows(here/'new_exclusions.tsv')
if new.keys()!=baseline.keys()-refined.keys(): raise SystemExit('new exclusions mismatch')
for L,(old,ub) in new.items():
    if baseline[L][1]!=old or old<10**12 or ub>=10**12: raise SystemExit(f'excluded bound mismatch {L}')
print('all new exclusions exact old/new comparisons: PASS')
