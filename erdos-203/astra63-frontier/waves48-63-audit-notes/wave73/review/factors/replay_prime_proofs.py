"""Explicit live verification of exact 170 ledger prime targets, not a TSV membership test."""
import hashlib, json, pathlib, runpy, subprocess, sys
def require(cond,msg):
    if not cond: raise ValueError(msg)
base=pathlib.Path(sys.argv[1]); ledger=pathlib.Path(sys.argv[2])
pins=[
('wave65/review/derived-primality/verify_max_primes.py','4ffe600fc7151e1caad409a936777bdf4d98cbe41443ef92f57f56c9cab1f49d'),
('wave65/review/derived-primality/max_primes.json','28d5a54e1b21d05242cdca5a40e5ff754d52c7ca8ff15447ea90caec591ac0fd'),
('wave65/review/derived-h3/h3_full_pinned.tsv','62cac62ccee61cf23342d1f0a6ad64cf7ffa816eddcb8f292d2dee8e19285b50'),
('wave67/source/02_ecpp_strict_and_cache/verify_ecpp_strict_w67.py','b891a90ca71aff3119f829b7862d40b41b2f82cd743f5bb1b9e214e1d7a40318'),
('wave66/source/01_issue4_live_and_primality/p173_ecpp_cert.json','d91701512bcea764d73354a96bf83516817b93f6be6a50cfa0650c1736b7b65e')]
paths=[]
for rel,sha in pins:
    p=base/rel; require(hashlib.sha256(p.read_bytes()).hexdigest()==sha,'pin '+rel); paths.append(p)
pk,pd,ts,ec,ed=paths
rows=[json.loads(s) for s in ledger.read_text().splitlines()]
primes={int(q) for r in rows for q in r['roots']}
pk_data=json.loads(pd.read_text())
e=int(json.loads(ed.read_text())['prime_decimal'])
ge={q for q in primes if q>=2**64}
lt=primes-ge
require(len(primes)==170 and len(ge)==18 and len(lt)==152,'count')
require(ge==set(pk_data['proved'])|{e} and e not in pk_data['proved'],'target mismatch')
check=runpy.run_path(str(pk))['deterministic_mr64']
require(all(check(q) for q in lt),'MR64 failed')
subprocess.run([sys.executable,'-B','-O',str(pk),str(ts),str(pd)],check=True)
subprocess.run([sys.executable,'-B','-O',str(ec),str(ed)],check=True)
print('LIVE PASS: 152 distinct MR64 + 17 distinct Pocklington + 1 ECPP = 170 distinct ledger prime targets')
