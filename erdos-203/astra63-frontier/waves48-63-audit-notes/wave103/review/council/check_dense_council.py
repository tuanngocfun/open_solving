import math,csv,json,pathlib
p=pathlib.Path('/tmp/w103audit/input')
L=int(json.load(open(p/'w103_ge1200_pool_analysis.json'))['meta']['L_ultra_hp19'])
lim=5_000_000
s=bytearray(b'\1')*(lim+1); s[:2]=b'\0\0'
for q in range(2,math.isqrt(lim)+1):
 if s[q]:s[q*q::q]=b'\0'*((lim-q*q)//q+1)
actual=[q for q in range(5,lim+1) if s[q] and pow(2,L,q)==1 and pow(3,L,q)==1]
rows=[tuple(map(int,r)) for r in list(csv.reader(open(p/'w103_ultra_hp19_pool_5m.tsv'),delimiter='\t'))[1:]]
if actual!=[r[0] for r in rows]:raise RuntimeError('pool mismatch')
counts={}
for q,a,b,e in rows:
 if e!=math.lcm(a,b) or L%e:raise RuntimeError('joint order')
 for x,d in [(2,a),(3,b)]:
  if pow(x,d,q)!=1:raise RuntimeError('order')
  t=d
  for i in range(2,math.isqrt(d)+1):
   if t%i==0:
    if pow(x,d//i,q)==1:raise RuntimeError('nonminimal')
    while t%i==0:t//=i
  if t>1 and pow(x,d//t,q)==1:raise RuntimeError('nonminimal')
n=2000;side=math.isqrt(n)+1
for name,pool in [('1M',[r for r in rows if r[0]<=10**6]),('5M',rows),('order100',[r for r in rows if r[3]<=100])]:
 singleton=0;H=0
 for q,*_ in pool:
  from collections import Counter
  a=[pow(2,j,q) for j in range(side)]
  b=[pow(3,j,q) for j in range(side)]
  h=max(Counter(a[i//side]*b[i%side]%q for i in range(n)).values())
  if h==1 and q not in (5,7,11,13):singleton+=1
  H+=h
 counts[name]={'n':n,'pool':len(pool),'H':H,'singleton_leaves':singleton}
print(json.dumps({'direct_power_census':len(actual),'all_minimal_orders':True,'counts':counts},indent=2))
