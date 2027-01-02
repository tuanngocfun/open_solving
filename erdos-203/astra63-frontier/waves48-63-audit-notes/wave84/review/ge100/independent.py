"""Wave 84 independent audit: W83 lattice-index matching basis, independent census and direct GMP, recursive matching with witness."""
import argparse, hashlib, json, math, subprocess
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from ge100_base import PILOTS,BATCH,RESIDUALS,need,orders,matching,full_product,pf
NEW={
10879920:'17936057/18921600',
10068480:'429488657/453081600',
10044000:'19042493/20088000',
10728900:'45774341/48280050',
10350000:'706644727/745200000',
10838880:'61672031/65033280',
10174500:'86841113/91570500',
10532160:'59942573/63192960',
10592400:'120595459/127108800',
10627200:'37357/39360'}
NEW_RES={10068480:[(40273921,10068480)],10174500:[(40698001,10174500)],10532160:[(60852481,1170240)],10627200:[(201916801,5313600)]}
ALL=PILOTS|BATCH|NEW
PROMOTED={10805760:'1219/2701440',10783080:'80909/474455520'}
def max_matching(pe,k=16):
 top=sorted(pe,key=lambda z:(z[1],z[0]))[:k]
 edges={(i,j):top[i][1]*top[j][1] for i,j in combinations(range(len(top)),2) if full_product(*top[i],*top[j])}
 scale=math.lcm(*edges.values()) if edges else 1
 weights={(i,j):scale//v for (i,j),v in edges.items()}
 @lru_cache(None)
 def solve(v):
  if not v:return 0,()
  i,*rest=v; rest=tuple(rest); best=solve(rest)
  for j in rest:
   w=weights.get((i,j))
   if w:
    y,sub=solve(tuple(k for k in rest if k!=j))
    if y+w>best[0]:best=(y+w,((i,j),)+sub)
  return best
 value,pairs=solve(tuple(range(len(top))))
 return F(value,scale),[[*top[i],*top[j]] for i,j in pairs]
def read_gcd(path):
 return {int(l):int(g,16) for l,g in (line.split() for line in path.read_text().splitlines())}
def factor_order_bin_cap(B,d):
 step=math.lcm(d,2)
 n=((22000000-1)//step+1)*step+1
 count=0;prod=1
 while prod*n<=B:
  prod*=n;n+=step;count+=1
 return count
def divisor_list(n):
 a=[]
 for d in range(1,math.isqrt(n)+1):
  if n%d==0:a.extend([d] if d*d==n else [d,n//d])
 return sorted(a)
def analyze_G(l,G,pe,charge,pairs,residual_expected=None):
 r=G; factors=[]; tail=F()
 for p,e in sorted(pe.items()):
  n=0
  while r%p==0:r//=p;n+=1
  need(n>0,'known factor absent');factors.append([p,e,n])
 R=r;bins={};cap=F();bin_rows=[]
 for d in divisor_list(l):
  B=math.gcd(R,pow(2,d,R)-1,pow(3,d,R)-1) if R>1 else 1
  for j,V in bins.items():
   if d%j==0:
    need(B%V==0,'bad bin partition');B//=V
  bins[d]=B
  if B>1:
   c=factor_order_bin_cap(B,d)
   cap+=F(c,d);bin_rows.append([d,hex(B),c])
 need(math.prod(bins.values())==R,'bin product')
 if residual_expected is not None:
  for p,e in residual_expected:
   need(p>22000000 and orders(p)==e and l%e==0,'residual prime order')
   n=0
   while r%p==0:r//=p;n+=1
   need(n>0,'missing residual factor');factors.append([p,e,n]);tail+=F(1,e)
  need(r==1 and math.prod(p**v for p,e,v in factors)==G,'full product residual mismatch')
 else:
  tail=None
 mass=sum((F(1,e) for p,e in pe.items()),F())
 return dict(L=l,gcd_hex=hex(G),gcd_bits=G.bit_length(),factors=factors,residual_hex=hex(R),bins=bin_rows,matched_pairs=pairs,mass=str(mass),charge=str(charge),tail=None if tail is None else str(tail),ap_tail=str(cap),ap_upper_bound=str(mass-charge+cap),exact_bound=None if tail is None else str(mass-charge+tail))
def main():
 a=argparse.ArgumentParser();a.add_argument('--repo',type=Path,required=True);a.add_argument('--census-bin',type=Path,required=True);a.add_argument('--gcd-file',type=Path,required=True);a.add_argument('--out',type=Path,required=True);args=a.parse_args()
 base=args.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
 path=base/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'
 shard={}
 for s in (17,18,19):
  for L in map(int,(path/f's{s}_ge100.txt').read_text().split()):
   need(L not in shard,'duplicate period');shard[L]=s
 need(len(shard)==557 and set(ALL|PROMOTED)<=shard.keys() and len(ALL)==23,'bad IDs')
 raw=subprocess.check_output([str(args.census_bin),'22000000',*map(str,sorted(shard))]);sha=hashlib.sha256(raw).hexdigest()
 need(sha=='fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d','census digest')
 pe=defaultdict(dict)
 for l,p,e in (map(int,s.split()) for s in raw.splitlines()):
  need(l in shard and p not in pe[l] and l%e==0 and orders(p)==e,'invalid census row');pe[l][p]=e
 need(sum(map(len,pe.values()))==49240,'census count')
 matches={};ranks=[]
 for l in shard:
  mass,charge,pairs=matching(pe[l].items());matches[l]=mass,charge,pairs
  if l not in PILOTS:ranks.append((mass-charge,l))
 ranks.sort()
 need([l for _,l in ranks[:10]]==list(BATCH) and [l for _,l in ranks[10:20]]==list(NEW),'ranking mismatch')
 prior=set(PILOTS)|set(BATCH)
 nonpos=[l for l in sorted(shard) if l not in prior and matches[l][0]-matches[l][1]>=1]
 need(len(nonpos)==248,'nonpositive count')
 positive_remaining=sum(1 for l in shard if l not in ALL and matches[l][0]-matches[l][1]<1)
 need(positive_remaining==286,'positive remaining known-only count')
 flips=[]; best_nonpos=[]
 for l in nonpos:
  mass,greedy,_=matches[l]
  opt,pairs=max_matching(pe[l].items())
  need(opt>=greedy,'max matching < greedy')
  margin=1-mass+opt
  row=dict(L=l,shard=shard[l],greedy_margin=str(1-mass+greedy),max_margin=str(margin),weight=str(opt),matched_pairs=pairs)
  if margin>0:flips.append(row)
  else:best_nonpos.append(row)
 need({x['L']:x['max_margin'] for x in flips}==PROMOTED,'promotion mismatch')
 # Old direct GMP outputs independently recomputed and peer-certified in W83.
 gcds=read_gcd(base/'wave83/review/ge100/direct_gcd.txt');fresh=read_gcd(args.gcd_file)
 need(set(fresh)==set(NEW)|set(PROMOTED),'new direct GCD coverage')
 need(not set(gcds)&set(fresh) and set(gcds)==prior,'prior gcd coverage')
 gcds.update(fresh)
 rows=[]
 for l,bound in ALL.items():
  mass,charge,pairs=matches[l]
  row=analyze_G(l,gcds[l],pe[l],charge,pairs,(RESIDUALS|NEW_RES).get(l,[]));row['shard']=shard[l]
  need(F(row['exact_bound'])==F(bound) and F(row['ap_upper_bound'])==F(bound) and F(bound)<1,'bound mismatch')
  rows.append(row)
 promoted=[]
 for row in flips:
  l=row['L'];lb=analyze_G(l,gcds[l],pe[l],F(row['weight']),row['matched_pairs']);lb['shard']=shard[l];promoted.append(lb)
 args.out.write_text(json.dumps(dict(status='PASS',public_count=len(shard),occurrences=49240,census_sha256=sha,prior13_pinned_independent_gcds=13,fresh_gcds=len(fresh),certified_rows=rows,positive_remaining_known=positive_remaining,screened_nonpositive=len(nonpos),promoted=flips,promoted_full_G=promoted,closest_nonpositive=sorted(best_nonpos,key=lambda r:(-F(r['max_margin']),r['L']))[:5],next10=[dict(L=l,known_margin=str(1-net),shard=shard[l]) for net,l in ranks[20:30]]),separators=(',',':'))+'\n')
if __name__=='__main__':main()
