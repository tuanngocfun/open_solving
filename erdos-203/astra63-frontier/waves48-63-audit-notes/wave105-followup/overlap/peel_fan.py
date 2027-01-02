import json
from peel import peel
from overlap import exact
from pathlib import Path
rows=[]
for M in [210,240,300]:
    p=peel(M)
    for cols in [45,50]:
        result=exact(2000,cols,M,pool=p['remaining'])
        result['strict']=result['base_B'] < 2000
        print(result,flush=True)
        rows.append(result)
        Path('peel_fan.json').write_text(json.dumps(rows,indent=2)+'\n')
