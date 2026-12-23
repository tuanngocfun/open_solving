import json,subprocess,tempfile,sys
from pathlib import Path
src=Path(sys.argv[1]); data=json.loads((src/'wave32_tiered_ledger.json').read_text())
mutations={
 "negative_global": lambda d: d['tiers'][-1].update(global_S='-1'),
 "false_scope":lambda d:d.update(status='SOLVED'),
 "wrong_floor":lambda d:d['q101_131_discrepancy_resolved']['row_floors_S'].__setitem__(0,'0'),
 "fake_scale":lambda d:d.update(scale_S='1'),
 "wrong_delta":lambda d:d['tiers'][4].update(delta_global_from_2_S='0'),
 "missing_baseline":lambda d:d.pop('w29_30_audited_baseline'),
 "wrong_release":lambda d:d['release_baselines_untouched'].update(pure_ip_le_2_W18B01=99999999),
}
for name,f in mutations.items():
    d=json.loads(json.dumps(data)); f(d)
    with tempfile.TemporaryDirectory() as td:
        p=Path(td); (p/'wave32_tiered_ledger.json').write_text(json.dumps(d)); (p/'v.py').write_bytes((src/'verify_wave32_master_ledger.py').read_bytes())
        a=subprocess.run([sys.executable,'-B','-O',str(p/'v.py')],capture_output=True); b=subprocess.run([sys.executable,'-B',str(p/'v.py')],capture_output=True)
        print(name,'optimized_accept',a.returncode==0,'normal_accept',b.returncode==0)
