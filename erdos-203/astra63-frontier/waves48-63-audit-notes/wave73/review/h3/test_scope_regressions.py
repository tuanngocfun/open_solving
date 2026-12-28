#!/usr/bin/env python3
"""Small synthetic mutations of public Wave73 ledger; no changed artifacts retained."""
import copy,json,subprocess,sys,tempfile
from pathlib import Path

scope=Path(__file__).with_name('verify_all48_scope.py')
replay=Path(__file__).with_name('replay_factor_inputs.py')
source=Path(sys.argv[1]); baseline=Path(sys.argv[2]); old=Path(sys.argv[3]); repo=sys.argv[4]
rows=[json.loads(l) for l in baseline.read_text().splitlines()]
def cmd(path,*args): return subprocess.run([sys.executable,'-B','-O',str(path),*map(str,args)],capture_output=True,text=True)
def write(path,arr): path.write_text(''.join(json.dumps(r)+'\n' for r in arr))
with tempfile.TemporaryDirectory() as tmp:
    package=Path(tmp); p=package/'01_h3_full_48_support_ledger'; p.mkdir(); f=p/'h3_support_all48.jsonl'
    cases=[]
    bad=copy.deepcopy(rows); bad[0]['factor_inputs'].pop(0); cases.append(('missing_fp_LC',bad))
    cases.append(('empty',[])); cases.append(('missing_row',rows[:-1])); cases.append(('duplicate_row',rows[:-1]+[rows[0]]))
    bad=copy.deepcopy(rows); bad[0]['roots']['02']=bad[0]['roots'].pop('2'); cases.append(('noncanonical_modulus',bad))
    bad=copy.deepcopy(rows); bad[0]['roots']['13'].append(2); cases.append(('duplicate_root',bad))
    for name,bad in cases:
        write(f,bad); c=cmd(scope,f)
        if c.returncode==0: raise RuntimeError(f'FAIL: {name} accepted')
        print(f'PASS rejected {name}')
    write(f,rows); s=f.read_text().replace('"row": 1,','"row": 1, "row": 1,',1); f.write_text(s)
    if cmd(scope,f).returncode==0: raise RuntimeError('duplicate JSON key accepted')
    print('PASS rejected duplicate JSON key')
    bad=copy.deepcopy(rows); bad[0]['factor_inputs'][0][1]*=2; bad[0]['factor_inputs'][0][2]['2']+=1
    write(f,bad)
    previous=cmd(old,'--pkg-dir',package,'--repo-dir',repo)
    if previous.returncode: raise RuntimeError('old gate did not reproduce product substitution acceptance')
    print('REPRODUCED old gate accepts altered input integer with consistent factorization')
    if cmd(replay,source,f).returncode==0: raise RuntimeError('new replay accepted altered factor input')
    print('PASS rejected substituted factor input at exact source arithmetic')
print('PASS 8/8 new regression checks')
