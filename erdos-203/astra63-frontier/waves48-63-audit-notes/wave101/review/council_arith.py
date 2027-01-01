import pathlib,json,math,hashlib,collections,sys
d=pathlib.Path(__file__).resolve().parent
src=pathlib.Path(sys.argv[1]) if len(sys.argv)>1 else d.parent/'input/w101_ge100_open397_certificates.json'
rows=json.loads(src.read_bytes())['certificates']; r={v['L']:v for v in rows}
def need(c,msg):
 if not c: raise ValueError(msg)
need(len(r)==len(rows)==397,'row count')
P={L:math.prod(p**v for p,v in c['factors']) for L,c in r.items()}
proof=json.loads((d/'prime/lucas_proofs.json').read_text())
need(proof['input_sha256']==hashlib.sha256(src.read_bytes()).hexdigest(),'prime pin')
nodes={int(k):v for k,v in proof['nodes'].items()}; known=set()
for p,c in sorted(nodes.items()):
 fs=c['factors'];a=c['witness']
 if p==2: need(fs==[] and a==1,'base')
 else:
  need(p>2 and type(a)==int and 1<a<p and fs and len({q for q,e in fs})==len(fs),'node')
  need(all(type(q)==type(e)==int and q in known and e>0 for q,e in fs),'recursive proof')
  need(math.prod(q**e for q,e in fs)==p-1,'complete p-1')
  need(pow(a,p-1,p)==1 and all(math.gcd(pow(a,(p-1)//q,p)-1,p)==1 for q,e in fs),'Lucas')
 known.add(p)
ps={p for c in rows for p,v in c['factors']};need(ps<=known,'all submitted primes')
for L,c in r.items():
 fs=c['factors'];need(len({p for p,v in fs})==len(fs),'distinct')
 for p,v in fs:
  need(type(p)==type(v)==int and v>0 and p in known,'types')
  pv=p**v;need(pow(2,L,pv)==pow(3,L,pv)==1 and (pow(2,L,pv*p)!=1 or pow(3,L,pv*p)!=1),'valuation')
seen={}
def put(L,bits,ok,source,hexval=None):
 need(L in r and bits==P[L].bit_length() and ok,('GCD',L,bits,ok))
 if hexval is not None:need(int(hexval,16)==P[L],'full GCD hex')
 seen.setdefault(L,[]).append(source)
for nm,formatter in [('gcd_b/input.txt',lambda x:(int(x[0]),int(x[1]))),('gcd_c/stdin.txt',lambda x:(int(x[0]),int(x[1],16))),('gcd_d/rows.tsv',lambda x:(int(x[0]),math.prod(int(p)**int(v) for p,v in zip(x[2::2],x[3::2]))))]:
 for line in (d/nm).read_text().splitlines():
  L,prod=formatter(line.split());need(prod==P[L],('input',L,nm))
for line in (d/'gcd_b/rows.jsonl').read_text().splitlines():
 q=json.loads(line);put(q['L'],q['gcd_bits'],q['matches'] is True,'b')
for line in (d/'gcd_c/raw.txt').read_text().splitlines():
 L,ok,bits,h,t=line.split();put(int(L),int(bits),ok=='1','c',h)
for line in (d/'gcd_d/result.tsv').read_text().splitlines():
 L,n,bits,ok,t=line.split();need(int(n)==r[int(L)]['prime_count'],'count');put(int(L),int(bits),ok=='1','d')
for p in sorted((d/'gcd_finish').glob('in*.txt')):
 entries=[(int(L),int(prod)) for L,prod in map(str.split,p.read_text().splitlines())]
 need(all(prod==P[L] for L,prod in entries),'finish input')
 out=p.with_name(p.name.replace('in','out').replace('.txt','.jsonl'))
 if out.exists():
  vals=[json.loads(x) for x in out.read_text().splitlines()]
  need([q['L'] for q in vals]==[L for L,p in entries[:len(vals)]],'finish output sequence')
  for q in vals:put(q['L'],q['gcd_bits'],q['matches'] is True,out.name)
print(json.dumps({'status':'PASS' if len(seen)==397 else 'PARTIAL','unique_gcd_matches':len(seen),'remaining':len(set(r)-set(seen)),'duplicate_rows':sum(len(x)-1 for x in seen.values()),'counts':dict(collections.Counter(k for v in seen.values() for k in v)),'prime_nodes_verified':len(known),'submitted_primes':len(ps),'factor_incidences':sum(len(c['factors']) for c in rows)},indent=2))
