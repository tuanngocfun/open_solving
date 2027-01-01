#!/usr/bin/env python3
import sys,json,hashlib,importlib.util
from pathlib import Path
base=Path(sys.argv[1]); root=Path(sys.argv[2])/'erdos-203/astra63-frontier/waves48-63-audit-notes'
paths={'pock':root/'wave65/review/derived-primality/verify_max_primes.py','pock_json':root/'wave65/review/derived-primality/max_primes.json','ecpp':root/'wave67/source/02_ecpp_strict_and_cache/verify_ecpp_strict_w67.py','ecpp_json':root/'wave66/source/01_issue4_live_and_primality/p173_ecpp_cert.json'}
pins={'pock':'4ffe600fc7151e1caad409a936777bdf4d98cbe41443ef92f57f56c9cab1f49d','pock_json':'28d5a54e1b21d05242cdca5a40e5ff754d52c7ca8ff15447ea90caec591ac0fd','ecpp':'b891a90ca71aff3119f829b7862d40b41b2f82cd743f5bb1b9e214e1d7a40318','ecpp_json':'d91701512bcea764d73354a96bf83516817b93f6be6a50cfa0650c1736b7b65e'}
for k,p in paths.items():
 if hashlib.sha256(p.read_bytes()).hexdigest()!=pins[k]:raise RuntimeError(f'pin fail {k}')
def load(k):
 spec=importlib.util.spec_from_file_location(k,paths[k]);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
rows=json.loads((base/'w103_h3_all48_ledger.json').read_text())['rows']
q={p for r in rows for p in r['bad_primes']};small={p for p in q if p<2**64};large=q-small
pock=load('pock');ecpp=load('ecpp')
if not all(pock.deterministic_mr64(p) for p in small):raise RuntimeError('small prime fail')
P=json.loads(paths['pock_json'].read_text());E=json.loads(paths['ecpp_json'].read_text());ep=int(E['prime_decimal'])
if large!=set(P['proved'])|{ep}:raise RuntimeError('large target mismatch')
checked=set()
for p in P['proved']:pock.check_certificate(p,P['certificates'],checked)
ecpp.verify_ecpp_cert(E)
print(json.dumps({'pinned_artifacts':4,'distinct_candidate_primes':len(q),'incidences':sum(len(r['bad_primes']) for r in rows),'mr64_primes':len(small),'pocklington_primes':len(P['proved']),'pocklington_nodes':len(checked),'ecpp_primes':1,'status':'PASS'},indent=2))
