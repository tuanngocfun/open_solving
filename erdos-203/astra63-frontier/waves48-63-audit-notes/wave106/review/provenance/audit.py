import ast, hashlib, importlib.util, json, pathlib, subprocess, tempfile, zipfile, sys
from unittest.mock import patch
root=pathlib.Path('/tmp/w106/input')
repo=pathlib.Path('/tmp/w106/repo')
def sha(b):return hashlib.sha256(b).hexdigest()
spec=importlib.util.spec_from_file_location('master',root/'run_w106_cleanroom_check.py')
master=importlib.util.module_from_spec(spec);spec.loader.exec_module(master)
actual={p.relative_to(root).as_posix():sha(p.read_bytes()) for p in root.rglob('*') if p.is_file() and p.name not in ('MANIFEST_SHA256.json','MANIFEST_SHA256.txt')}
manifest=json.loads((root/'MANIFEST_SHA256.json').read_text())
txt=dict((name,h) for h,name in (line.split('  ',1) for line in (root/'MANIFEST_SHA256.txt').read_text().splitlines()))
with zipfile.ZipFile(root.parent/'input.zip') as z:
    names=z.namelist()
    matches=all(sha(z.read(n))==sha((root/n).read_bytes()) for n in names)
result={'zip_hash':sha((root.parent/'input.zip').read_bytes()),'zip_member_count':len(names),'zip_distinct':len(set(names)), 'zip_member_byte_matches':matches,'manifest_bijection':actual==manifest==txt,'manifest_count':len(actual)}
result['python_actual_ast']={str(p.relative_to(root)):{'assert':sum(isinstance(n,ast.Assert) for n in ast.walk(ast.parse(p.read_text()))),'bare_except':sum(isinstance(n,ast.ExceptHandler) and n.type is None for n in ast.walk(ast.parse(p.read_text())))} for p in sorted(root.rglob('*.py'))}
result['tests']={}
with tempfile.TemporaryDirectory() as tmp:
    fake=pathlib.Path(tmp)
    with patch.object(master,'ROOT',fake):
        result['tests']['missing_manifest']=master.check_manifest()
        (fake/'MANIFEST_SHA256.json').write_text('{}')
        result['tests']['empty_manifest']=master.check_manifest()
        (fake/'MANIFEST_SHA256.txt').write_text('totally wrong')
        result['tests']['wrong_txt_ignored']=master.check_manifest()
with tempfile.TemporaryDirectory() as tmp:
    fake=pathlib.Path(tmp)
    # actual outer runner, all seven child scripts report empty object and show optimization
    (fake/'run_w106_cleanroom_check.py').write_bytes((root/'run_w106_cleanroom_check.py').read_bytes())
    for rel in master.SCRIPTS:
        p=fake/rel;p.parent.mkdir(parents=True,exist_ok=True);p.write_text("import json,sys\nprint(json.dumps({'child_opt':sys.flags.optimize}))\n")
    for flag in ['-B','-BO']:
        p=subprocess.run([sys.executable,flag,str(fake/'run_w106_cleanroom_check.py')],capture_output=True,text=True)
        result['tests'][flag]={'exit':p.returncode,'result':json.loads(p.stdout)}
result['runner_omitted_programs']=sorted(str(p.relative_to(root)) for p in root.rglob('*') if p.suffix in ('.cpp','.py','.lean') and p.name!='run_w106_cleanroom_check.py' and p.relative_to(root).as_posix() not in master.SCRIPTS)
result['candidate_head']=subprocess.check_output(['git','-C',str(repo),'rev-parse','HEAD'],text=True).strip()
result['prior_manifest']={}
prior=repo/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave105-followup'
print(json.dumps(result,indent=2,sort_keys=True))
