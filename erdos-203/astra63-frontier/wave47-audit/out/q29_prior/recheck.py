import runpy,json,collections,concurrent.futures,sys
from pathlib import Path
base=Path(__file__).resolve().parents[1]
d=runpy.run_path(str(base/'r_q29/verify_q29.py'))
sys.path.insert(0,str(base/'d_m3'))
import moment_full as MF
prior=sorted(d['w44elim']|d['w45elim']|d['w46elim'])
def work(c):
    return {'canon':c,**MF.check({'canon':c})}
if __name__=='__main__':
    with open(Path(__file__).with_name('results.jsonl'),'w') as f,concurrent.futures.ProcessPoolExecutor(max_workers=3) as pool:
        for row in pool.map(work,prior):
            f.write(json.dumps(row)+'\n');f.flush()
    print(collections.Counter(json.loads(x)['status'] for x in open(Path(__file__).with_name('results.jsonl'))))
