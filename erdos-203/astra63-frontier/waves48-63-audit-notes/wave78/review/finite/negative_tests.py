import subprocess,os,pathlib,tempfile,json,argparse
p=argparse.ArgumentParser()
p.add_argument('source',type=pathlib.Path)
p.add_argument('repo',type=pathlib.Path)
args=p.parse_args()
src=args.source.resolve()
root=args.repo.resolve()
relpaths=[pathlib.Path('erdos-203/astra63-frontier/waves48-63-audit-notes/wave67/provenance-w64/selected')/p for p in ['wave_64/w64_s3/replay_inputs/s19_in95_100.txt','wave_62/w62_s5_dir2_s19/s19_in95_100.txt']]
tests=[]
def run(label,repo,args,expected):
    p=subprocess.run(['python3','-B','-O',str(src)]+args,capture_output=True,text=True,env=dict(os.environ,ERDOS_REPO_DIR=str(repo)))
    tests.append({'name':label,'rc':p.returncode,'stderr_expected':expected,'stdout_empty':not p.stdout.strip(),'passed':p.returncode!=0 and expected in p.stderr and not p.stdout.strip()})
run('count_zero',root,['--count','0'],'count must be >= 1')
run('count_over_public_gap',root,['--count','86'],'exceeds gap size 85')
run('prime_cutoff_below_minimum',root,['--prime-cutoff','999'],'prime_cutoff must be >= 1000')
with tempfile.TemporaryDirectory() as tmp:
    temp=pathlib.Path(tmp)
    for rel in relpaths:
        (temp/rel).parent.mkdir(parents=True,exist_ok=True)
        (temp/rel).write_bytes((root/rel).read_bytes())
    p=temp/relpaths[0]; raw=p.read_bytes(); p.write_bytes(raw+b'\n'+raw.split()[0]+b'\n')
    run('duplicate_same_set_W64',temp,['--count','1'],'W64 SHA mismatch')
    p.write_bytes(raw)
    p=temp/relpaths[1]; p.unlink()
    run('missing_W62',temp,['--count','1'],'missing public W62 file')
print(json.dumps(tests,indent=2))
if not all(t['passed'] for t in tests): raise SystemExit(1)
