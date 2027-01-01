import hashlib,json,subprocess,sys,tempfile,zipfile
from pathlib import Path
root=Path(sys.argv[1]).resolve()
zpath=root/'input.zip'
script=root/'src/w105_provenance_manifest_v9.py'
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run(args):
 p=subprocess.run(args,capture_output=True,text=True)
 return p.returncode,p.stdout,p.stderr
def unique_object(pairs):
 d={}
 for k,v in pairs:
  if k in d:raise ValueError("duplicate key "+k)
  d[k]=v
 return d
with zipfile.ZipFile(zpath) as z:
 names=z.namelist();m=json.loads(z.read('MANIFEST_SHA256.json'),object_pairs_hook=unique_object)
 files=m['files'];z_result={'crc':z.testzip(),'entries':len(names),'unique_names':len(set(names)), 'sha256':digest(zpath),'bytes':zpath.stat().st_size,'manifest_sha256':hashlib.sha256(z.read('MANIFEST_SHA256.json')).hexdigest(),'entries_verified':sum(hashlib.sha256(z.read(k)).hexdigest()==v['sha256'] and len(z.read(k))==v['bytes'] for k,v in files.items()),'membership_match':set(names)==set(files)|{'MANIFEST_SHA256.json'}}
stat={}
for flag in ['-B','-BO']:
 rc,out,err=run([sys.executable,flag,str(script),'--pkg-dir',str(root/'src')])
 j=json.loads(out);stat[flag]={'rc':rc,'valid':j['valid'],'manifest_count':j['authenticated_match_count'],'warnings':j['syntax_warning_or_error_count'],'stderr':err}
cp=j['lineage_checkpoints'];edges=[]
for a,b in zip(cp,cp[1:]):
 rc,out,err=run(['git','-C',str(root/'repo'),'merge-base','--is-ancestor',a['commit'],b['commit']])
 edges.append({'edge':a['id']+'->'+b['id'],'status':rc,'stderr':err})
# Local archival contract fixtures: a self-contained manifest is an integrity index,
# not proof that the archived member universe was complete.
cases={}
with tempfile.TemporaryDirectory() as t:
 p=Path(t);file=p/'notes.txt';file.write_text('historical coverage remains unknown\n')
 one={'notes.txt':{'sha256':digest(file),'bytes':file.stat().st_size}}
 manifest=p/'MANIFEST_SHA256.json'
 samples={
 'one_member_internally_consistent':json.dumps({'files':one,'file_count':1}),
 'one_member_wrong_metadata':json.dumps({'files':one,'file_count':42,'package_status':'RELEASE','schema_version':'unknown'}),
 'empty_archive':json.dumps({'files':{},'file_count':42}),
 }
 for name,contents in samples.items():
  if name=='empty_archive':file.unlink()
  manifest.write_text(contents)
  rc,out,err=run([sys.executable,'-BO',str(script),'--pkg-dir',str(p)])
  d=json.loads(out);cases[name]={'exit':rc,'valid':d['valid'],'members':d['authenticated_match_count'],'errors':d['errors']}
result={'zip':z_result,'stock_replay':stat,'git_edges':edges,'local_contract_examples':cases}
print(json.dumps(result,indent=2))
