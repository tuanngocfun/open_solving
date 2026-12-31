#!/usr/bin/env python3
"""Independent native-GMP/histogram confirmatory replay of the smaller
witnesses. Requires sibling fan_cpp.cpp and thresholds.json; run from any cwd.
"""
from pathlib import Path
import json, subprocess, tempfile
root = Path(__file__).resolve().parent
p = json.loads((root/'thresholds.json').read_text())
sizes = {L: [next(r['winner']['n'] for r in p['rows'] if r['period']==L and r['width']==k) for k in (2,3,4)] for L in (55440,65520)}
old = 'std::vector<unsigned>{1600,1000,800}:std::vector<unsigned>{1200,800,600}'
def fmt(a): return 'std::vector<unsigned>{'+','.join(map(str,a))+'}'
src = (root/'fan_cpp.cpp').read_text()
if src.count(old)!=1:
    raise RuntimeError('unexpected independent source')
src=src.replace(old, fmt(sizes[55440])+':'+fmt(sizes[65520]))
with tempfile.TemporaryDirectory() as tmp:
    cpp=Path(tmp)/'thresholds.cpp'
    exe=Path(tmp)/'thresholds'
    cpp.write_text(src)
    subprocess.run(['g++','-O3','-std=c++17','-Wall','-Wextra','-Werror',str(cpp),'-lgmpxx','-lgmp','-o',str(exe)],check=True)
    result=subprocess.check_output([str(exe)],text=True)
q=json.loads(result)
accepted=0
for pool in q['pools']:
    for i,r in enumerate(pool['cases']):
        w=next(x['winner'] for x in p['rows'] if x['period']==pool['period'] and x['width']==i+2)
        if not (r['max_upper']==w['fan_upper'] and r['n']==w['n'] and r['H']==w['H'] and r['min_cost']==w['min_cost'] and r['strict']):
            raise ValueError('independent result mismatch')
        accepted+=1
if accepted!=6: raise ValueError('incomplete result')
print(result,end='')
