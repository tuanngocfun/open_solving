import argparse,ast,hashlib,json,math,itertools
from fractions import Fraction as F
from pathlib import Path

def need(b,msg):
 if not b: raise ValueError(msg)
def factors(n):
 r=[]
 for q in range(2,math.isqrt(n)+1):
  if n%q==0:
   r.append(q)
   while n%q==0:n//=q
  if n==1:break
 if n>1:r.append(n)
 return r
def divs(n):
 return sorted({d for i in range(1,math.isqrt(n)+1) if n%i==0 for d in [i,n//i]})
def prime(p):
 return p>=2 and all(p%d for d in range(2,math.isqrt(p)+1))
def norm(p,e,q):
 a,b=pow(2,e//q,p),pow(3,e//q,p)
 g=a if a!=1 else b
 logs={pow(g,i,p):i for i in range(q)}
 need(len(logs)==q,'projection order')
 u,v=logs[a],logs[b]
 return (1,v*pow(u,-1,q)%q) if u else (0,1)
def residual(G,L,rows):
 R=G
 known=[]
 for p,e in rows.items():
  need(prime(p) and L%e==0 and pow(2,e,p)==pow(3,e,p)==1 and all(not pow(2,e//q,p)==pow(3,e//q,p)==1 for q in factors(e)),'prime/order')
  v=0
  while R%p==0:
   R//=p;v+=1
  need(v>0 and pow(2,L,p**v)==pow(3,L,p**v)==1,'valuation')
  known.append((p,e,v))
 rem=R;bs=[]
 for d in divs(L):
  if rem==1:break
  z=math.gcd(rem,pow(2,d,rem)-1,pow(3,d,rem)-1)
  if z==1:continue
  b=1
  while (z2:=math.gcd(rem,z))>1:
   rem//=z2;b*=z2
  step=math.lcm(d,2);first=((22_000_000-1)//step+1)*step+1
  c=0;prod=1
  while prod*(first+step*c)<=b:prod*=first+step*c;c+=1
  bs.append(dict(d=d,bin_hex=hex(b),cap=c,first=first,step=step))
 need(rem==1 and R==math.prod(int(x['bin_hex'],16) for x in bs) and G==R*math.prod(p**v for p,e,v in known),'full reconstruction')
 return R,bs,known

def calc(L,rows,bs,qs,ks,dirs):
 proj={(p,q):norm(p,e,q) if e%q==0 else None for p,e in rows.items() for q in qs}
 group=[[p for p in rows if proj[p,q]==direction] for q,direction in zip(qs,dirs)]
 weights={p:F(1,e)*math.prod(F(q,q-k) if proj[p,q]==direction else F(1) for q,k,direction in zip(qs,ks,dirs)) for p,e in rows.items()}
 best=None
 for a in itertools.combinations(group[0],ks[0]):
  second=sorted(set(group[1])-set(a),key=lambda p:weights[p],reverse=True)[:ks[1]]
  if len(second)!=ks[1]:continue
  m=sum(weights.values(),F(0))-sum(weights[p] for p in (*a,*second))
  candidate=(m,tuple(a),tuple(second))
  if best is None or candidate<best:best=candidate
 if best is None:return None
 tail=sum(F(x['cap'],x['d'])*math.prod(F(q,q-k) if x['d']%q==0 else F(1) for q,k in zip(qs,ks)) for x in bs)
 return best[0],tail,best[1:]
def main():
 a=argparse.ArgumentParser()
 for n in ('census','direct','modular','source','out'):a.add_argument('--'+n,type=Path,required=True)
 args=a.parse_args()
 raw=args.census.read_bytes();need(hashlib.sha256(raw).hexdigest()=='fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d','census sha')
 need(args.direct.read_bytes()==args.modular.read_bytes(),'GCD mismatch')
 gs={int(r[0]):int(r[1],16) for line in args.direct.read_text().splitlines() if (r:=line.split())}
 rows={L:{} for L in gs}
 for line in raw.splitlines():
  L,p,e=map(int,line.split())
  if L in rows:
   need(p not in rows[L],'duplicate')
   rows[L][p]=e
 src=ast.parse(args.source.read_text())
 cert=next(ast.literal_eval(n.value) for n in src.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='CERTIFIED_WITNESSES' for t in n.targets))
 rs=[]
 for rec in cert:
  L=rec['L']
  if L not in gs:continue
  G=gs[L];R,bs,known=residual(G,L,rows[L]);qs=tuple(rec['moduli']);ks=tuple(rec['ks']);dirs=tuple(map(tuple,rec['dirs']))
  kb,tb,selected=calc(L,rows[L],bs,qs,ks,dirs)
  tot=kb+tb
  out=dict(L=L,gcd_hex=hex(G),gcd_bits=G.bit_length(),known_primes=known,residual_hex=hex(R),bins=bs,moduli=qs,ks=ks,dirs=dirs,selected=selected,known_bound=str(kb),tail=str(tb),total=str(tot),margin=str(1-tot),pass_bound=tot<1,source_total=rec['total_bound'],source_bound_equal=tot==F(rec['total_bound']),source_digest_match_hex=(hashlib.sha256(format(G,'x').encode()).hexdigest()==rec['gcd_sha256']),source_digest_match_hexprefix=(hashlib.sha256(hex(G).encode()).hexdigest()==rec['gcd_sha256']))
  rs.append(out);print({k:v for k,v in out.items() if k not in ('known_primes','gcd_hex','bins')})
 args.out.write_text(json.dumps(dict(rows=rs),indent=2)+'\n')
if __name__=='__main__':main()
