import tempfile, shutil, json, sys, subprocess, hashlib
from pathlib import Path
from fractions import Fraction
src=Path(sys.argv[1]).resolve();prev=Path(sys.argv[2]).resolve()
gate=Path(__file__).with_name('gate.py').resolve()
cases=['dropped_witness','duplicate_witness','false_witness','duplicate_matrix','forged_matrix_sum','forged_census_sum','dropped_census_row']
def dump(p,x):p.write_text(json.dumps(x))
for case in cases:
    with tempfile.TemporaryDirectory() as temp:
        root=Path(temp)/'bundle';shutil.copytree(src,root)
        if 'witness' in case:
            p=next(root.glob('W46_S10*/*.json'));x=json.loads(p.read_text())
            if case=='dropped_witness':x['new_witnesses'].pop()
            elif case=='duplicate_witness':x['new_witnesses'][-1]=x['new_witnesses'][0]
            else:
                w=x['new_witnesses'][0];w['D']=[1] if w['D']!=[1] else [2]
            dump(p,x)
        elif 'matrix' in case:
            p=next(root.glob('W46_S6*/*.json'));x=json.loads(p.read_text())
            if case=='duplicate_matrix': x['results'][-1]=x['results'][0]
            else:
                r=x['results'][0];r['tot_joint_full_str']='0';r['margin_str']='1'
            dump(p,x)
        else:
            p=next(root.glob('W46_S1*/ff*.jsonl'));lines=p.read_text().splitlines()
            if case=='dropped_census_row':lines.pop()
            else:
                r=json.loads(lines[0]);r['upper']='1/2';r['deficit']='1/2';lines[0]=json.dumps(r)
            p.write_text('\n'.join(lines)+'\n')
        manifest=root/'SHA256SUMS.txt';rel=str(p.relative_to(root))
        manifest.write_text(''.join((hashlib.sha256(p.read_bytes()).hexdigest()+'  '+rel if l.split(maxsplit=1)[1]==rel else l)+'\n' for l in manifest.read_text().splitlines()))
        cp=subprocess.run([sys.executable,'-B','-O',str(gate),str(root),str(prev)],capture_output=True,text=True)
        if cp.returncode==0: raise RuntimeError('mutation accepted '+case)
        if 'bad digest' in cp.stderr: raise RuntimeError('did not rehash '+case)
        print(case,'REJECTED',cp.stderr.splitlines()[-1],flush=True)
