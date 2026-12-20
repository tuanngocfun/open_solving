"""Independent Wave4 interval replay, reusing Wave3's verified odds price model."""
import sys,json,hashlib
from pathlib import Path
from itertools import accumulate,product
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'wave2_audit'))
from split_linear import max_split
w3=root/'w3audit/occ_check.py'
args0=sys.argv.copy()
sys.argv=[str(w3),'--scores']
scope={'__file__':str(w3)}
src=w3.read_text().split('if args.repair_pilot or args.repair12:')[0]
exec(compile(src,str(w3),'exec'),scope)
sys.argv=args0
f,prior,lifted,rows,tails,forms,np,lcm=(scope[k] for k in ('f','prior','lifted','rows','tails','forms','np','lcm'))
S=10**9
bank=prior()
w4=root/'w4input/erdos203_wave4_master_release/manifests/noncube_occ_2285_manifest.json'
def read(p):
 def unique(seq):
  d=dict(seq)
  if len(d)!=len(seq):raise ValueError("Duplicate JSON keys")
  return d
 return json.loads(p.read_bytes(),object_pairs_hook=unique)
D=read(w4); N=D['N_tot']; K=D['k_star']; assert (N,K,D['global_lower_bound'],D['S'],D['S2'])==(2284,34,2285,S,S*S)
R=f.orbit_reps(False)
old=read(root/'w3input/erdos203_wave3_release/manifests/noncube_m12_global_manifest.json')
assert old['N_slice']==2250 and old['fail_count']==0
assert len(D['entries'])==len(D['interval_certificates'])==576
keys=list(product(R,range(12)))
assert [(tuple(i['rep']),i['t37']) for i in D['entries']]==keys
assert [(tuple(i['rep']),i['t37']) for i in D['interval_certificates']]==keys
assert sum(len(i['intervals']) for i in D['interval_certificates'])==1489
assert sum(j[1]-j[0]+1 for i in D['interval_certificates'] for j in i['intervals'])==19584
assert all(a=={k:v for k,v in b.items() if k!='idx'} for a,b in zip(old['entries'],D['entries']) if b['idx']!=293)
repair=read(root/'w3audit/occ_repair12_witness.json')
assert D['entries'][293]['slice_mass_integers']==repair['integer_weights']
assert all(all(a<=b for a,b in zip(z,z[1:])) for g,u,z in rows+tails)
print('CANONICAL 576 phases, monotone occupancy caps, inherited high branch frozen 2250 source',flush=True)
data=[[(g,u,v[k].numerator,v[k].denominator) for g,u,v in rows] for k in range(K)]
far=[[(g,u,v[k].numerator,v[k].denominator) for g,u,v in tails] for k in range(K)]
@lru_cache(2)
def geometry(r):
 ps=np.array([((x+12*z)%144,(y+24*z)%144) for x,y in f.safe_cells(False,r) for z in range(3)],dtype=np.int64)
 x,y=ps.T; mass=np.asarray(lifted(bank,r),dtype=np.int64)
 tags={u:(u[1]*x+u[2]*y)%u[0] for u in forms}
 return x,y,mass,tags
def price_geometry(r,t,e):
 x,y,mass,tags=geometry(r)
 hit=((x+26*y)%36==t).reshape(-1,3)
 m=(np.where(hit.sum(1)==0,2,3)[:,None]*(~hit)*mass[:,None]).ravel()
 assert np.all(m>=0) and sum(map(int,m))<2**63
 if e['mode']=='uniform_base':
  sid=np.zeros(len(m),dtype=np.int64);weights=[1];totals=[sum(map(int,m))]
 else:
  q=e['slice_modulus'];assert q in (4,12)
  lab=[tuple(t) for t in e['slice_labels']]
  assert len(lab)==len(set(lab))
  mp=np.full(q*q,-1,dtype=np.int64)
  for i,(a,b) in enumerate(lab): assert 0<=a<q and 0<=b<q;mp[a*q+b]=i
  sid=mp[x%q*q+y%q]
  assert np.all(sid[m>0]>=0)
  sid=np.maximum(sid,0)
  weights=e['slice_mass_integers']; assert len(weights)==len(lab) and all(type(w) is int and w>=0 for w in weights)
  assert 0<sum(weights)==e['normalizer_sum']
  totals=np.zeros(len(lab),dtype=np.int64)
  np.add.at(totals,sid,m)
  totals=list(map(int,totals))
  assert min(totals)>0 and totals==e['slice_base_totals']
 H=lcm(*totals)
 scaled=[w*(H//z) for w,z in zip(weights,totals)]
 den=H*sum(weights)
 peaks={}
 for u,tag in tags.items():
  g=u[0]
  h=np.zeros(len(weights)*g,dtype=np.int64)
  np.add.at(h,g*sid+tag,m)
  vals=h.reshape(-1,g).T.tolist()
  peaks[u]=S*max(sum(c*v for c,v in zip(row,scaled)) for row in vals)
 return peaks,den
def score(peaks,den,uk,n):
 rr=[[],[],[]];tt=[0,0,0]
 for g,u,a,b in data[uk]:rr[g].append(-(-(peaks[u]*a)//(den*b)))
 for g,u,a,b in far[uk]:tt[g]=max(tt[g],-(-(peaks[u]*a)//(den*b)))
 caps=[]
 for r,t in zip(rr,tt):
  sl=sorted(r,reverse=True)[:n]
  j=next((i for i,w in enumerate(sl) if w<=t),len(sl))
  caps.append([0,*accumulate(sl[:j]+[t]*(n-j))])
 return max_split(caps,n,S)
def verify(idx):
 e=D['entries'][idx];o=D['interval_certificates'][idx]
 assert e['idx']==idx==o['idx'] and e['mode']==o['mode']
 r=tuple(e['rep']);t=e['t37']
 peaks,den=price_geometry(r,t,e)
 at=0;zs=[]
 for lo,hi,z,w in o['intervals']:
  assert lo==at<=hi<K and len(w)==3 and sum(w)==N-lo
  v,sp=score(peaks,den,hi,N-lo)
  assert (v,sp)==(z,tuple(w)), (idx,lo,hi,v,sp,z,w)
  assert v<S*S
  at=hi+1;zs.append((z,lo,hi,w))
 assert at==K and len(zs)==o['interval_count'] and o['passed']
 worst=max(zs)
 return idx,len(zs),worst
if __name__=='__main__':
 count=0;worst=(-1,)
 with ProcessPoolExecutor(max_workers=6) as ex:
  for idx,n,v in ex.map(verify,range(576),chunksize=3):
   count+=n;worst=max(worst,(*v,idx))
   if idx%48==47:print(idx+1,'phases',count,'intervals',worst,flush=True)
 assert count==1489
 print('PASS 576 phases 1489 exact bounds cover 19584 keys, interval worst',worst,flush=True)
 assert worst[0]==D['worst_interval_upper_bound']['interval'][2]
