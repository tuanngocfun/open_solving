import json, subprocess, tempfile, sys, pathlib, hashlib, itertools
P=pathlib.Path
waves=P(sys.argv[1])
incoming=P(sys.argv[2])
sys.path.insert(0,str(incoming))
import w96_issue3_provenance_verifier as w
read=lambda p:json.loads((waves/p).read_text())
def chk(b,msg):
    if not b: raise ValueError(msg)
raw=waves/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
parts=[set(map(int,(raw/f's{s}_ge100.txt').read_text().split())) for s in (17,18,19)]
U=set.union(*parts)
chk([len(p) for p in parts]==[183,182,192] and len(U)==557,'canonical')
q=read('wave89/review/cohort_reconciliation.json')
A=set(q['certified85']); B={r['L'] for r in read('wave90/review/final_numeric_join.json')['rows']}
C=set(read('wave91/review/cohort.json')['prior22']); D={r['L'] for r in read('wave92/review/direction.json')['rows']}
chk([len(x) for x in (A,B,C,D)]==[85,45,22,8] and all(x.isdisjoint(y) for x,y in itertools.combinations([A,B,C,D],2)),'receipt partition')
cert=A|B|C|D; claims=set(q['claimed213'])
chk(cert<=claims<=U and len(claims)==213,'nested')
j=read('wave92/review/join.json')
b={k:set(v) for k,v in j['batches'].items()}
chk([len(b[k]) for k in ('1A','1B','1C','tail')]==[8,12,4,37] and b['1A']==D and len(set.union(b['1B'],b['1C'],b['tail']))==53 and set.union(b['1B'],b['1C'],b['tail'])==claims-cert,'batch partition')
ids=dict(CANONICAL_GE100_557=U,W89_CERTIFIED_85=A,W90_CERTIFIED_45=B,W91_CERTIFIED_22=C,W92_BATCH1A_IDS_8=D,CERTIFIED_160=cert,W89_UNVERIFIED_53=claims-cert,OTHER_OPEN_344=U-claims,OPEN_397=U-cert,BATCH_1B_12=b['1B'],BATCH_1C_4=b['1C'],TAIL_37=b['tail'])
def serialized(s): return ''.join(f'{x}\n' for x in sorted(s)).encode()
with tempfile.TemporaryDirectory(prefix='prov96-') as td:
    p=P(td)
    x=p/'census'
    subprocess.run(['g++','-O3','-std=c++17',str(waves/'wave95/review/registry95_census.cpp'),'-o',str(x)],check=True)
    cdata=subprocess.run([str(x)],input=serialized(U),capture_output=True,check=True).stdout
    rows=[tuple(map(int,l.split(b'\t'))) for l in cdata.splitlines()]
    chk(len(rows)==len({(L,p) for L,p,e in rows})==49240 and {L for L,p,e in rows}==U,'census')
    fold=(waves/'wave92/review/fold.tsv').read_bytes()
    chk(fold==(waves/'wave92/review/batch.tsv').read_bytes(),'fold')
    artifacts={k:serialized(v) for k,v in ids.items()}
    artifacts.update(MODERN_CENSUS_GE100_22M=cdata,W92_BATCH1A_GCD_8=fold)
    entries=[]
    for k,meta in w.CANONICAL_REGISTRY.items():
        rec={a:meta[a] for a in ('count','format','sha256','status')}
        rec['registry_key']=k
        if k in artifacts:
            f=p/k; f.write_bytes(artifacts[k]); rec['path']=str(f)
            chk(hashlib.sha256(artifacts[k]).hexdigest()==meta['sha256'],k)
        else:
            chk(k=='LEGACY_PROXY_748_READONLY','unknown role')
            rec.update(subtraction_state='UNSUBTRACTED',original_w87_w88_artifact_present=False)
        entries.append(rec)
    for name,records in [('full',entries),('partial',entries[:1]),('public_only',entries[:-1])]:
        path=p/(name+'.json'); path.write_text(json.dumps(records))
        proc=subprocess.run([sys.executable,'-BO',str(incoming/'w96_issue3_provenance_verifier.py'),'--verify-manifest',str(path)],capture_output=True,text=True)
        print(name,'exit',proc.returncode,json.loads(proc.stdout),flush=True)
for flag in ('-B','-BO'):
    p=subprocess.run([sys.executable,flag,str(incoming/'w96_issue3_provenance_verifier.py'),'--selftest'],check=True,capture_output=True,text=True)
    print(flag,json.loads(p.stdout),flush=True)
