from verify_h_bounded import *
def main():
 q=7; stats=Counter();t=time.monotonic()
 for N in range(13):
  local=Counter()
  for c in allcounts(q,N):
   local['histograms']+=1
   if h_coeff(q,c) is not None:local['proved_no_cover']+=1;continue
   possible,ans,n=exact_cover(q,c)
   local['exact_positive_candidates']+=1
   local['search_nodes']+=n
   if not possible:
    print("COUNTEREXAMPLE",q,N,c,n,flush=True);return
  stats.update(local);print(N,dict(local),flush=True)
 print('SUMMARY',dict(stats),'elapsed',time.monotonic()-t)
if __name__=='__main__':main()
