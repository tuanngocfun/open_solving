"""Independently parallelize largest rows while primary runner handles N19 and ascending."""
import pathlib,subprocess,json,sys,math,concurrent.futures
HERE=pathlib.Path(__file__).resolve().parent
SRC=pathlib.Path(sys.argv[1]) if len(sys.argv)>1 else HERE.parent.parent/'input/erdos203_wave102_hard_frontier_and_h3_gate_v2/w102_n17_n19_factorization_register.json'
J=json.loads(SRC.read_text())
P={r['L']:math.prod(f['p']**f['v'] for f in r['factorization']) for r in J['records']}
def run(L):
    q=subprocess.run([str(HERE/'register_gcdr')],input=f'{L}\n{P[L]}\n',text=True,capture_output=True)
    r=json.loads(q.stdout);r['exit_code']=q.returncode
    print(json.dumps(r),flush=True)
    return r
periods=sorted(set(P)-{J['N_19']},reverse=True)[:6]
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
    futures=[ex.submit(run,L) for L in periods]
    with open(HERE/'register_tail_results.jsonl','w') as f:
        for fut in concurrent.futures.as_completed(futures):
            f.write(json.dumps(fut.result())+'\n');f.flush()
