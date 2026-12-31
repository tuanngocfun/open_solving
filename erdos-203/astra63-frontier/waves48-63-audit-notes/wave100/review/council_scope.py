import re, sys, json, math
from fractions import Fraction
from pathlib import Path
import gmpy2
root=Path(sys.argv[1] if len(sys.argv)>1 else '.')
p=root/'erdos-203/period-12252240/Period17.lean'
rows=[tuple(map(int,m)) for m in re.findall(r'⟨(\d+), (\d+), (\d+), (\d+), (\d+)⟩',p.read_text())]
def req(flag,msg):
    if not flag: raise ValueError(msg)
N=12252240
req(N==math.lcm(*range(1,18)),"N")
req(len(rows)==len(set(r[0] for r in rows))==192,"count")
qs=[2,3,5,7,11,13,17]
T=[t for t in range(60) if t%4 and t%3 and t%5]
bound=Fraction(0)
for p,v,o2,o3,o6 in rows:
    req(p>3 and all(p%d for d in range(2,math.isqrt(p)+1)) and v>0, f'prime {p}')
    for a,o in [(2,o2),(3,o3),(6,o6)]:
        req(o>0 and N%o==0 and pow(a,o,p)==1 and all(o%q!=0 or pow(a,o//q,p)!=1 for q in qs),f'order {p} {a}')
    e=math.lcm(o2,o3)
    req(e%o6==0,f'order6 {p}')
    h=math.gcd(60,e//o6)
    if p in (5,7,31): req(h=={5:4,7:3,31:5}[p],f'anchor {p}')
    else: bound+=Fraction(h*max(sum(t%h==c for t in T) for c in range(h)),len(T)*e)
P=math.prod(p**v for p,v,*_ in rows)
a=(gmpy2.mpz(1)<<N)-1
G=int(gmpy2.gcd(a,pow(gmpy2.mpz(3),N)-1))
req(P==G,"full GCD")
req(bound==Fraction(69743,70720)<1,"bound")
D1,D2=55440,65520
div1={d for d in range(1,D1+1) if D1%d==0}
div2={d for d in range(1,D2+1) if D2%d==0}
req(N%D1==N%D2==0 and len(div1)==len(div2)==120 and len(div1&div2)==60 and len(div1|div2)==180,"divisors")
data=json.loads((root/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave92/review/join.json').read_text())['ids']
cohort=set(data['canonical'])
req(len(cohort)==len(data['canonical'])==557 and not cohort&(div1|div2),"GE100 membership")
req(len(set(data['finite_union']))==160 and len(set(data['remaining']))==397 and set(data['finite_union'])|set(data['remaining'])==cohort and not set(data['finite_union'])&set(data['remaining']),"partition")
print(json.dumps({'previous_period':N,'verified_prime_rows':len(rows),'full_gcd_bit_length':G.bit_length(),'exact_coverage_bound':str(bound),'prior_strict':True,'ratios':[N//D1,N//D2],'distinct_divisor_counts':[len(div1),len(div2),len(div1&div2),len(div1|div2)],'ge100_size':len(cohort),'ge100_range':[min(cohort),max(cohort)],'ge100_intersection':len(cohort&(div1|div2)),'frontier':len(set(data['finite_union'])),'remaining':len(set(data['remaining']))},indent=2,sort_keys=True))
