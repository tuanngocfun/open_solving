"""Direct-GCD independent support strip, without regenerating the full order census."""
import argparse,json,math,time
from fractions import Fraction as F
from pathlib import Path
from independent import NEW,NEW_RES,PROMOTED,read_gcd,analyze_G,max_matching
from ge100_base import need,orders,matching
def main():
 a=argparse.ArgumentParser();a.add_argument('--gcd-file',type=Path,required=True);a.add_argument('--out',type=Path,required=True);r=a.parse_args()
 # Await file from direct GMP producer, which flushes each row.
 for _ in range(160):
  gs=read_gcd(r.gcd_file)
  if set(gs)==set(NEW)|set(PROMOTED):break
  time.sleep(1)
 need(set(gs)==set(NEW)|set(PROMOTED),'incomplete GCD file')
 B=22000000;mask=bytearray(b'\x01')*(B+1);mask[:2]=b'\x00\x00'
 for p in range(2,math.isqrt(B)+1):
  if mask[p]:mask[p*p:B+1:p]=b'\x00'*((B-p*p)//p+1)
 prime_list=[p for p in range(5,B+1) if mask[p]]
 result=[]
 for L,G in gs.items():
  pe={};rem=G
  for p in prime_list:
   if rem%p==0:
    e=orders(p);need(L%e==0,'bad order');pe[p]=e
    while rem%p==0:rem//=p
    if rem==1:break
  mass,greedy,pairs=matching(pe.items())
  if L in NEW:
   out=analyze_G(L,G,pe,greedy,pairs,NEW_RES.get(L,[]))
   need(F(out['exact_bound'])==F(NEW[L])==F(out['ap_upper_bound']) and F(NEW[L])<1,'bad new bound')
  else:
   charge,pairs=max_matching(pe.items())
   need(1-mass+charge==F(PROMOTED[L]),'bad promotion margin')
   out=analyze_G(L,G,pe,charge,pairs,[])
  result.append(out)
 r.out.write_text(json.dumps(dict(status='PASS',sieve_count=len(prime_list),fresh_rows=result),separators=(',',':'))+'\n')
if __name__=='__main__':main()
