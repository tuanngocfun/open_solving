import json,math,fractions,itertools,sys,pathlib
HERE=pathlib.Path(__file__).resolve().parent
SRC=pathlib.Path(sys.argv[1]) if len(sys.argv)>1 else HERE.parent.parent/'input/erdos203_wave102_hard_frontier_and_h3_gate_v2/w102_n17_n19_factorization_register.json'
j=json.loads(SRC.read_text())
P={r['L']:math.prod(x['p']**x['v'] for x in r['factorization']) for r in j['records']}
labels=[{'L':r['L'],'k':r['k'],'valid':fractions.Fraction(r['k'].split('*')[0] if isinstance(r['k'],str) else r['k'])*j['N_17']==r['L']} for r in j['records']]
intersections=[(a,b) for a,b in itertools.combinations(P,2) if math.gcd(a,b) in P]
bad=[(a,b) for a,b in intersections if math.gcd(P[a],P[b])!=P[math.gcd(a,b)]]
print(json.dumps({'k_labels':labels,'intersection_count':len(intersections),'inconsistent_intersections':bad},indent=2))
if not all(r['valid'] for r in labels) or bad:sys.exit(1)
