"""Fixed-weight targeted falsification of transfer to budget 2299; no theorem at 2300."""
from occ2285 import D,N,K,read,score,price_geometry,w4,S,root
if __name__=='__main__':
 rows=D['direct_hard_phase_checks']; worst=(-1,)
 for d in rows:
  i=d['idx'];e=D['entries'][i];assert (d['rep'],d['t37'])==(e['rep'],e['t37'])
  p,t=price_geometry(tuple(e['rep']),e['t37'],e)
  (z,k,sp)=max((z,k,sp) for k in range(K) for z,sp in [score(p,t,k,N-k)])
  assert (z,k,sp)==(d['worst_charge_num'],d['worst_k'],tuple(d['worst_split']))
  print('direct',i,k,z,sp,flush=True)
 for i in (243,271,293,327,552):
  e=D['entries'][i];p,t=price_geometry(tuple(e['rep']),e['t37'],e)
  k=28;n=2299-k
  z,s=score(p,t,k,n)
  print('pilot',i,'k',k,'N',n,'score',z,'split',s,'fails',z>=S*S,flush=True)
 print('PASS all 11 direct Wave4 summaries; pilot above is single-occupancy, frozen laws',flush=True)
