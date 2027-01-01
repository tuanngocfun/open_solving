import json, pathlib, subprocess, sys, time, hashlib, collections
here=pathlib.Path(__file__).resolve().parent
source=pathlib.Path(sys.argv[1]) if len(sys.argv)>1 else here.parent.parent/'input'/'w101_ge100_open397_certificates.json'
rows=json.loads(source.read_text())['certificates']
lines=[str(len(rows))]
for row in rows:
    ps=[p for p,v in row['factors']]; cc=row['center']
    if len(set(ps))!=len(ps) or len(set(cc))!=len(cc) or not set(cc)<=set(ps) or len(cc)!=row['width'] or row['grid_type']!='grid_1x1': raise ValueError(row['L'])
    lines.append(' '.join(map(str,[row['L'],row['n'],len(cc),len(ps),*cc,*ps])))
start=time.monotonic()
subprocess.run(['g++','-O3','-std=c++17','-Wall','-Wextra','-Werror',str(here/'replay.cpp'),'-o',str(here/'replay.bin')],check=True)
result=subprocess.run([str(here/'replay.bin')],input='\n'.join(lines)+'\n',text=True,capture_output=True,check=True)
proof=[]
for row,out in zip(rows,result.stdout.splitlines(),strict=True):
    L,n,H,B,mc,margin,count=map(int,out.split())
    expected=[row[k] for k in ['L','n','H','B_direct','min_cost_dp','margin']]
    if [L,n,H,B,mc,margin]!=expected or not (B<n and H-n==row['H_minus_n'] and mc==H-B and row['strict_unsat'] is True): raise ValueError((expected,out))
    proof.append(dict(L=L,n=n,H=H,B=B,min_cost=mc,margin=margin,center_assignments=count))
report=dict(status='PASS',source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),rows=len(proof),assignments=sum(r['center_assignments'] for r in proof),minimum_margin=min(r['margin'] for r in proof),elapsed_seconds=round(time.monotonic()-start,3),certificates=proof)
(here/'evidence.json').write_text(json.dumps(report,indent=2)+'\n'); print({k:v for k,v in report.items() if k!='certificates'})
