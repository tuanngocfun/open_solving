"""Exact width-three fan pilot, reusing the independent complete-pool mask builder."""
import itertools
import json
from large_jtree_independent import prime_pool, masks, fan, require

def main():
    rows={}
    for L in (55440,65520):
        P=prime_pool(L)
        m=masks(P,400)
        baseline=fan(m,(5,7))
        center_sets=[(5,7,p) for p in P[:6] if p not in (5,7)]
        ext=[fan(m,c) for c in center_sets]
        ext.sort(key=lambda x:-x['min_cost'])
        require(all(x['min_cost']>=baseline['min_cost'] for x in ext),'nested center monotonicity')
        rows[str(L)]={"n":400,"H":baseline['H'],"width2":baseline,"width3_ranked":ext,"gap":ext[0]['max_upper']-400,
                     "strict_excluded":ext[0]['max_upper']<400}
    print(json.dumps(rows,sort_keys=True,indent=2))
if __name__=='__main__':main()
