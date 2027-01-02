import json,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent/'tools'))
from screen_smooth_47 import peel
from verify_mod36_smooth53 import coefficients,evaluate,orbit_representatives
raw=dict(map(int,l.split()) for l in (Path(__file__).resolve().parent.parent/'census'/'pool.txt').read_text().splitlines())
anchors={int(q):ps for q,ps in json.loads(Path('data/order35000_mod36.json').read_text())['anchors'].items()}
weights=json.loads(Path('data/smooth53_mod36.json').read_text())['weights']
results=[]
for cap in (51000,52000,53000,54000,55000):
    r={p:e for p,e in raw.items() if e<=cap}
    live,rounds=peel(r)
    row={'cap':cap,'pool':len(r),'core':len(live),'peel_levels':[len(x) for x in rounds]}
    try:
        core={p:r[p] for p in live}
        groups=coefficients(core,anchors)
        reps=orbit_representatives(core)
        bounds=[evaluate(groups,rep,w) for rep,w in zip(reps,weights)]
        row.update(bounds=[str(x) for x in bounds],worst=str(max(bounds)),worst_decimal=f'{float(max(bounds)):.12f}',strict=max(bounds)<1)
    except Exception as exc:row['error']=str(exc)
    print(json.dumps(row),flush=True)
