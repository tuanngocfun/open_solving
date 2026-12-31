"""Show the exact difference between fixture-byte authentication and object-level mathematical validation."""
import copy, json, sys, tempfile, shutil
from pathlib import Path
S=Path(sys.argv[1]);W=Path(sys.argv[2]);sys.path.insert(0,str(S))
import w97_manifest_binding as m
j=json.loads((W/'join.json').read_bytes()); d=json.loads((W/'direction.json').read_bytes())
cases={
'original':(j,d),
'wrong_scope':(dict(j,scope='Unrelated scope'),d),
'missing_nested_id_lists':(dict(j,ids={}),d),
'missing_nested_role_counts':(dict(j,counts={}),d),
'wrong_bound':(j,copy.deepcopy(d)),
}
cases['wrong_bound'][1]['rows'][0]['bound']='0/1'
out={}
for name,(J,D) in cases.items():
    state,err=m.verify_join_and_direction(J,D)
    with tempfile.TemporaryDirectory() as tmp:
        t=Path(tmp)
        for f in ('join.json','direction.json','fold.tsv','batch.tsv'):
            shutil.copyfile(W/f,t/f)
        if J!=j: (t/'join.json').write_text(json.dumps(J))
        if D!=d: (t/'direction.json').write_text(json.dumps(D))
        file_res=m.verify_fixture_directory(str(t))
    out[name]=dict(object_helper_pass=state,object_err=err,fixture_directory_status=file_res['status'],fixture_error=file_res['error_code'])
print(json.dumps(out,sort_keys=True,indent=2))
