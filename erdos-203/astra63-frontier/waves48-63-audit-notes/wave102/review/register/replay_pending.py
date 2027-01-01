"""Resume exact arithmetic in fresh process; append one line per finished period."""
import concurrent.futures,json,math,pathlib,subprocess,sys
D=pathlib.Path(__file__).resolve().parent
src=pathlib.Path(sys.argv[1])
J=json.loads(src.read_text())
P={r['L']:math.prod(f['p']**f['v'] for f in r['factorization']) for r in J['records']}
known={}
for p in D.glob('*results.jsonl'):
    for line in p.read_text().splitlines():
        r=json.loads(line);L=r['L']
        if L not in P or r['equal'] is not True or r['exit_code']!=0 or r['actual_bits']!=P[L].bit_length():raise ValueError(r)
        known[L]=r
periods=sorted(set(P)-set(known),reverse=True)
def verify(L):
    proc=subprocess.run([str(D/'register_gcdr')],input=f'{L}\n{P[L]}\n',text=True,capture_output=True)
    row=json.loads(proc.stdout);row['exit_code']=proc.returncode
    if row['equal'] is not True or row['exit_code'] != 0 or row['actual_bits']!=P[L].bit_length():raise ValueError(row)
    print(json.dumps(row),flush=True)
    return row
workers=int(sys.argv[2]) if len(sys.argv)>2 else 4
with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
    with (D/'register_resume_results.jsonl').open('a') as f:
        for fut in concurrent.futures.as_completed([ex.submit(verify,L) for L in periods]):
            f.write(json.dumps(fut.result())+'\n');f.flush()
