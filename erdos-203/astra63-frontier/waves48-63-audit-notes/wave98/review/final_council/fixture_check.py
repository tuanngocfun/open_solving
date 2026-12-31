"""Independent exact check of two finite fixture coverage witnesses."""
import ast
import json
import math
import pathlib
import sys
p = pathlib.Path(sys.argv[1]) / 'w98_compact_amo_binder.py'
t = ast.parse(p.read_text())
cores = next(ast.literal_eval(x.value) for x in t.body if isinstance(x, ast.AnnAssign) and getattr(x.target, 'id', '') == 'VERIFIED_MINIMAL_UNSAT_CORES')
result = {}
for L,m,ps in [(24,38,[5,7,13]),(48,373229,[5,7,13,17,97])]:
    g = math.gcd(2**L-1,3**L-1)
    matches = [[(a,b),[p for p in ps if (m * pow(2,a,p) * pow(3,b,p) + 1) % p == 0]] for a,b in cores[L]]
    ok = g == math.prod(ps) and all(x[1] for x in matches)
    if not ok:
        raise ValueError('Witness mismatch')
    result[L] = {'gcd':g,'product':math.prod(ps),'m':m,'coverage':matches,'complete_and_covered':ok}
print(json.dumps(result,indent=2))
