import importlib.util,json
from pathlib import Path
p=Path(__file__).resolve().parents[1]/'x_q31_finals'
spec=importlib.util.spec_from_file_location('finals',p/'finals31.py')
f=importlib.util.module_from_spec(spec);spec.loader.exec_module(f)
rows=json.loads((p/'finals31_results.json').read_text())
selected=json.loads(Path(__file__).with_name('final55_input.json').read_text())
if len(selected)!=55 or len({tuple(t) for t in selected})!=55 or selected!=[r['canon'] for r in rows]:raise ValueError('input mismatch')
for rec in rows:
 result=f.check(rec)
 if result['status']!='ELIM' or result['count']!=rec['count']:raise ValueError((rec['canon'],result))
 print(rec['canon'],'exact replay PASS',flush=True)
print('55/55')
