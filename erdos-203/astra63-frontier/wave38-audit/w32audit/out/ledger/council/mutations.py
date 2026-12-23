#!/usr/bin/env python3
import copy,contextlib,io,json,sys,tempfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent))
import pinned_consumer as p
root=Path(sys.argv[1] if len(sys.argv)>1 else 'w32audit')
sys.path.insert(0,str(root/'out/ledger'))
import verify_scope as old
key=next(iter(p.PIN)); orig=json.loads((root/key).read_bytes())
tests={
 'claim_solved':lambda d:d.update(status='SOLVED'),
 'tier_solved':lambda d:d['tiers'][4].update(status='RELEASE'),
 'rename_tier':lambda d:d['tiers'][2].update(name='ANY'),
 'wrong_delta':lambda d:d['tiers'][4].update(delta_global_from_2_S='0'),
 'wrong_release':lambda d:d['release_baselines_untouched'].update(pure_ip_le_2_W18B01=99999),
 'floor_reorder':lambda d:d['q101_131_discrepancy_resolved']['row_floors_S'].reverse(),
 'wrong_diff':lambda d:d['q101_131_discrepancy_resolved'].update(exact_diff_S='0'),
 'extra_field':lambda d:d.update(external_approval=True),
 'wrong_total':lambda d:d['tiers'][4].update(global_S='0'),
 'wrong_scale':lambda d:d.update(scale_S='1')}
for n,f in tests.items():
 d=copy.deepcopy(orig);f(d)
 with tempfile.TemporaryDirectory() as td:
  path=Path(td)/key;path.parent.mkdir(parents=True);path.write_text(json.dumps(d))
  try:
   with contextlib.redirect_stdout(io.StringIO()):old.main(path)
   accepted=True
  except (ValueError,KeyError):accepted=False
  try:p.auth(Path(td),key);pinned=True
  except ValueError:pinned=False
  print(n,'scope_accept',accepted,'pinned_accept',pinned)
  if pinned:raise RuntimeError('mutant admitted')
print('PINNED_REJECT 10/10')
