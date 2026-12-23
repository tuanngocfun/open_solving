#!/usr/bin/env python3
"""Mutations on isolated copies, no original source changes."""
from pathlib import Path
import tempfile,shutil,subprocess,sys,json
root=Path(__file__).resolve().parent
def set_json(path,k,v):
    d=json.loads(path.read_text());d[k]=v;path.write_text(json.dumps(d))
mutants=[
 ('false solved scope','final_ledger.json',lambda p:set_json(p,'scope','SOLVED')),
 ('double debit q57','final_ledger.json',lambda p:set_json(p,'final_global_S',2063053071945953512328120)),
 ('forged prefix','final_ledger.json',lambda p:set_json(p,'final_prefix_q_le_97_S',0)),
 ('false all-index label','inputs/baseline_w33.json',lambda p:set_json(p,'scope','unconditional')),
 ('fake zero schedule','inputs/new_schedule_w38.json',lambda p:set_json(p,'global_conditional',0)),
 ('forged q57 prior','inputs/new_q57_w38.json',lambda p:set_json(p,'prior_total','1')),
 ('modified council','inputs/q57_council_review.md',lambda p:p.write_bytes(p.read_bytes()+b'\nSOLVED\n')),
 ('missing input','inputs/old_schedule_w33.json',lambda p:p.unlink()),
 ('duplicate JSON','inputs/new_q57_w38.json',lambda p:p.write_text(p.read_text().replace('"scope":','"scope":"SOLVED","scope":',1))),
 ('mutated pin manifest','INPUT_PINS.json',lambda p:set_json(p,'new_q57_w38.json',{'sha256':'0'*64})),
]
def run(p):return subprocess.run([sys.executable,'-B','-O',str(root/'verify.py'),str(p)],capture_output=True,text=True)
r=run(root)
if r.returncode:raise RuntimeError(r.stderr)
print('positive authenticated ledger PASS')
for name,path,mut in mutants:
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)/'audit'
        shutil.copytree(root,p,ignore=shutil.ignore_patterns('SHA256SUMS.txt','test.log','verify.log'))
        mut(p/path)
        r=run(p)
        if not r.returncode:raise RuntimeError('mutation accepted: '+name)
        print('REJECT',name)
print(f'{len(mutants)}/{len(mutants)} negative mutations rejected; positive PASS')
