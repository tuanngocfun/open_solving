"""Independent exact arithmetic and compact-count replay; stdlib only."""
import sys,json,math,hashlib
from pathlib import Path
def pair(k):return (0,k*(k-1)//2)
def sinz(k):return pair(k) if k<=2 else (k-1,3*k-4)
def commander(k,g):
    a=c=0
    while k>g:
        full,left=divmod(k,g)
        a+=full+(left>1)
        c+=full*(g+g*(g-1)//2)
        if left>1:c+=left+left*(left-1)//2
        k=full+bool(left)
    return a,c+pair(k)[1]
def block(k):
    if k<=8:return pair(k)
    full,left=divmod(k,8)
    a=full+(left>1); c=36*full
    if left>1:c+=left+pair(left)[1]
    x,y=sinz(full+bool(left));return a+x,c+y
def binary(k):
    b=(k-1).bit_length() if k else 0
    return b,k*b
def run(path):
    d=json.loads(Path(path).read_text())
    w=d['run'];L=w['period']; p=d['primes']; G=math.gcd((1<<L)-1,3**L-1); rem=G
    if sorted(set(p))!=p:raise ValueError('prime list')
    for q in p:
        if q<2 or any(q%z==0 for z in range(2,math.isqrt(q)+1)) or rem%q:raise ValueError('factor')
        while rem%q==0:rem//=q
    if rem!=1:raise ValueError('incomplete factors')
    # For each point, cache residues with direct modular exponentiation.
    pts=list(map(tuple,d['initial_points'])); rows=[]
    def row(pt):
        a,b=pt
        if type(a)!=int or type(b)!=int or not(0<=a<L and 0<=b<L):raise ValueError('range')
        return tuple((-pow(pow(2,a,q)*pow(3,b,q)%q,-1,q))%q for q in p)
    if len(set(pts))!=len(pts):raise ValueError('initial uniqueness')
    rows=[row(pt) for pt in pts]; checks=0
    for step in d['trace']:
        m=int(step['m']); actual=tuple(m%q for q in p)
        if tuple(step['residues'])!=actual:raise ValueError('CRT')
        for rr in rows:
            if not any(x==y for x,y in zip(rr,actual)):raise ValueError('coverage')
            checks+=1
        pt=tuple(step['added']); rr=row(pt)
        if pt in pts or any(x==y for x,y in zip(rr,actual)):raise ValueError('uncovered')
        pts.append(pt);rows.append(rr)
    digest=hashlib.sha256(json.dumps(sorted(pts),separators=(',',':'),sort_keys=True).encode()).hexdigest()
    if digest!=w['terminal_points_sha256'] or w['final_point_count']!=len(pts) or len(d['trace'])!=w['rounds_completed']:raise ValueError('counts')
    ks=[len(set(r[i] for r in rows)) for i in range(len(p))]; v=sum(ks); result={}
    funcs={'pairwise':pair,'sinz':sinz,'commander4':lambda k:commander(k,4),'commander8':lambda k:commander(k,8),'block8':block,'binary':binary}
    for name,f in funcs.items():
        ac=[f(k) for k in ks];a=sum(x for x,y in ac);c=sum(y for x,y in ac)
        size=dict(primary_vars=v,aux_vars=a,total_vars=v+a,amo_clauses=c,total_clauses=c+len(pts))
        if name in w['terminal_encoding_sizes'] and size!=w['terminal_encoding_sizes'][name]:raise ValueError(name)
        result[name]={**size,'variables_headroom':20000-v-a,'cumulative_clause_headroom':200000-c-len(pts)}
    return dict(period=L,prime_count=len(p),gcd_bits=G.bit_length(),rounds=len(d['trace']),coverage_checks=checks,uncovered_checks=len(d['trace']),terminal_points=len(pts),terminal_digest=digest,sizes=result)
print(json.dumps([run(x) for x in sys.argv[1:]],indent=2,sort_keys=True))
