"""Exercise actual source fail-closed branching without asserting uncertified primality."""
import argparse, importlib.util, math, json
from pathlib import Path
def need(x,m):
 if not x:raise ValueError(m)
def main():
 a=argparse.ArgumentParser();a.add_argument('--source',type=Path,required=True);a.add_argument('--out',type=Path,required=True);r=a.parse_args()
 spec=importlib.util.spec_from_file_location('t01',r.source);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
 rows=[]
 for n in [1,40273921,60852481,2**61-1,1000003*1000033,40273921*40273921]:
  cert,uncert=m.factor_residual_failclosed(n)
  need(math.prod(p**v for p,v,_ in cert)*math.prod(uncert)==n,'product mismatch')
  for p,v,t in cert:need(p<=10**12 and p>1 and all(p%d for d in range(2,math.isqrt(p)+1)) and t=='trial_division_certified_prime','invalid certificate')
  if n==2**61-1:need(cert==[] and uncert==[n],'large factor incorrectly certified')
  rows.append(dict(n=n,cert=cert,uncert=uncert))
 # Independent AP-cap endpoint boundaries for both parity classes.
 checks=0
 for d in range(1,101):
  s=math.lcm(d,2); n=1+s*(1+(22000000-1)//s);P=1
  for k in range(1,5):
   P*=n+(k-1)*s
   need(m.ap_count_cap(P,d)==k and m.ap_count_cap(P-1,d)==k-1,'cap boundary')
   checks+=2
 r.out.write_text(json.dumps(dict(status='PASS',factor_cases=rows,ap_boundary_checks=checks),indent=2)+'\n')
if __name__=='__main__':main()
