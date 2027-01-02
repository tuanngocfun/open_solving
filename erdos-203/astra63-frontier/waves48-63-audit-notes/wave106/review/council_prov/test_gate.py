import json,shutil,subprocess,sys,tempfile
from pathlib import Path
from gate import validate,child_args
source=Path('/tmp/w106/input')
results={'positive':validate(source),'negative':{},'actual_child_optimize':[]}
with tempfile.TemporaryDirectory() as td:
    root=Path(td)/'input'
    for name,modify in [
      ('missing_json',lambda r:(r/'MANIFEST_SHA256.json').unlink()),
      ('missing_txt',lambda r:(r/'MANIFEST_SHA256.txt').unlink()),
      ('empty_json',lambda r:(r/'MANIFEST_SHA256.json').write_text('{}')),
      ('bad_text',lambda r:(r/'MANIFEST_SHA256.txt').write_text('x')),
      ('tamper_claim',lambda r:(r/'CLAIMS.json').write_text('{}')),
      ('extra',lambda r:(r/'EXTRA').write_text('x')),
      ('missing_source',lambda r:(r/'CLAIMS.json').unlink()),
      ('symlink',lambda r:(r/'link').symlink_to(source/'CLAIMS.json')),
    ]:
        shutil.copytree(source,root)
        modify(root)
        try:
            validate(root)
        except ValueError as e:
            results['negative'][name]=str(e)
        else: raise RuntimeError(f'accepted {name}')
        shutil.rmtree(root)
    script=Path(td)/'flag.py'
    script.write_text('import sys;print(sys.flags.optimize)')
    for level in [0,1,2]:
        observed=int(subprocess.check_output(child_args(script,level),text=True))
        if observed!=level: raise RuntimeError('not propagated')
        results['actual_child_optimize'].append(observed)
print(json.dumps(results,sort_keys=True))
