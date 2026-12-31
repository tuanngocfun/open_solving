"""Independent ordinary-data integrity checks for Wave 99 manifest."""
import json, hashlib, sys, tempfile, copy
from pathlib import Path
sys.path.insert(0,sys.argv[1])
import w99_redteam_and_manifest as w
pkg = Path(sys.argv[1]).resolve()
def check(manifest, directory):
    try:
        result=w.verify_provenance_manifest(manifest,directory)
        return {'ok':result[0],'reason':result[1]}
    except (ValueError, AttributeError, TypeError, KeyError, OSError) as exc:
        return {'exception':type(exc).__name__}
def redigest(m):
    body={k:v for k,v in m.items() if k!='manifest_sha256'}
    m['manifest_sha256']=hashlib.sha256(json.dumps(body,sort_keys=True,separators=(',',':'),ensure_ascii=True).encode()).hexdigest()
def scenario(m, fn, root=pkg):
    m=copy.deepcopy(m)
    fn(m)
    redigest(m)
    return check(m,root)
clean=w.build_provenance_manifest(pkg,{})
results={'clean_empty_receipts':check(clean,pkg),'actual_input_names':sorted(p.name for p in pkg.iterdir()), 'actual_reference_bytes_present':{x:(pkg/x).is_file() for x in w.PINNED_W92_FIXTURES}}
results['non_digest_receipt_label']=scenario(clean,lambda m:m['provenance_chain']['receipt_digests'].update({'jtree':'not a sha256'}))
results['missing_receipt_digests']=scenario(clean,lambda m:m['provenance_chain'].pop('receipt_digests'))
results['nested_extra_field']=scenario(clean,lambda m:m['governance_lock'].update({'extra_status':'not-in-schema'}))
results['float_role_count']=scenario(clean,lambda m:m['bindings'].update({'role_count':15.0,'largest_prime_count':61.0}))
results['unverified_label']=scenario(clean,lambda m:m['reference_fixtures']['join.json'].update({'label_status':'VERIFIED'}))
results['malformed_governance']=scenario(clean,lambda m:m.update({'governance_lock':[]}))
with tempfile.TemporaryDirectory() as td:
    t=Path(td)
    m=w.build_provenance_manifest(t,{})
    results['empty_package']=check(m,t)
    (t/'unlisted_directory').mkdir()
    (t/'unlisted_directory'/'data.json').write_text('{}')
    results['nested_file_not_inventory']=check(m,t)
    (t/'package_note.md').write_text('ordinary test input')
    results['top_level_added_file']=check(m,t)
print(json.dumps(results,indent=2,sort_keys=True))
