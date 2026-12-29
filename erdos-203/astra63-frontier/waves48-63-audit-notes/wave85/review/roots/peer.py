#!/usr/bin/env python3
"""Independent targeted checks; no imported Wave 85 validators."""
from pathlib import Path
from collections import Counter
from math import prod, gcd, isqrt
import argparse,hashlib,json,subprocess
from sympy import isprime

def need(x,msg):
    if not x: raise ValueError(msg)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text())
def key(r):return tuple(r['shape']),int(r['q']),int(r['m'])
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--repo',required=True,type=Path);ap.add_argument('--source',required=True,type=Path);ap.add_argument('--out',required=True,type=Path);a=ap.parse_args()
    b=a.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
    head=subprocess.check_output(['git','-C',str(a.repo),'rev-parse','HEAD'],text=True).strip()
    need(head=='3c8d5de9b4fe4302ebfb6fded8e3049ca567d705','head')
    pins=read(a.source/'w85_pins_cache.json')['pins']
    # All six manifest inventories (bytes, exact file membership), not only existence.
    manifests={}
    for w in (82,83,84):
        for part in ('source','review'):
            root=b/f'wave{w}'/part
            m=root/'SHA256SUMS.txt'; entries={}
            for line in m.read_text().splitlines():
                if not line.strip():continue
                h,p=line.split('  ',1);p=str(Path(p));need(p not in entries and len(h)==64,'manifest unique')
                entries[p]=h
                need(sha(root/p)==h,'manifest digest '+p)
            real={str(x.relative_to(root)) for x in root.rglob('*') if x.is_file() and x!=m}
            need(real==set(entries),'manifest membership')
            need(str(m.relative_to(b)) in pins and pins[str(m.relative_to(b))]==sha(m),'manifest pin')
            need(all(pins.get(str((root/p).relative_to(b)))==h for p,h in entries.items()),'payload pins')
            manifests[f'{w}/{part}']=len(entries)
    # Direct certificate verification with independent implementation, using SymPy deterministic <2^64 leaf test.
    cert=b/'wave79/source/w79_t07_residual_certs.json'
    ledger=b/'wave77/review/residual/residual-independent.log'
    gen=b/'wave65/review/derived-h3/certify_beta11_h3_all_minors.py'
    regen=b/'wave79/review/certs/regenerated-certificates.json'
    for p in (regen,ledger,gen):
        need(pins.get(str(p.relative_to(b)))==sha(p),'pin '+str(p.name))
    z=read(cert)
    need(sha(cert)==sha(regen)=='2f12827c8fdefe9292fe04ee79ab35619e53df2a180ae7388f9b0a157dc40a96','regen and explicit inherited digest')
    need(z['gen_sha256']==sha(gen),'generator hash')
    logs=[json.loads(line) for line in ledger.read_text().splitlines() if line.startswith('{')]
    need(len(logs)==len({r['row'] for r in logs})==48,'historical log unique')
    L={r['row']:r for r in logs if int(r['residual'])>1}
    need(len(L)==45,'nontrivial count')
    seen=set();primes=set()
    for r in z['row_factorizations']:
        row=r['row']; need(row not in seen and row in L,'row identity')
        seen.add(row); n=int(r['residual'])
        need(r['shape']==L[row]['shape'] and n==int(L[row]['residual']),'row coupling')
        need(n.bit_length()==r['residual_bits'],'bits')
        need(r['square_mult']==(2 if isqrt(n)**2==n else 1),'square')
        f={int(p):e for p,e in r['factors'].items()}
        need(prod(p**e for p,e in f.items())==n and all(p>19 and type(e) is int and e>0 for p,e in f.items()),'factor product')
        primes.update(f)
    need(seen==set(L),'coverage')
    small={p for p in primes if p<2**64};large=primes-small
    need(all(isprime(p) for p in small),'small prime')
    def recursive(n,c):
        need(int(c['n'])==n and c['bits']==n.bit_length(),'root identity')
        if c['method']=='det_mr_64':
            need(n<2**64 and isprime(n),'leaf')
            return 1
        need(c['method']=='pocklington_n_minus_1','method')
        fs={int(k):e for k,e in c['nm1_factors'].items()}
        need(prod(p**e for p,e in fs.items())==n-1,'n-1 factorization')
        need(set(c['witnesses'])==set(c['sub_certs'])==set(c['nm1_factors']),'certificate support')
        children=0
        for p,e in fs.items():
            w=c['witnesses'][str(p)]
            need(pow(w,n-1,n)==1 and gcd(pow(w,(n-1)//p,n)-1,n)==1,'Lucas congruences')
            children+=recursive(p,c['sub_certs'][str(p)])
        return children+1
    need(set(map(int,z['pocklington_certs_gt64']))==large,'large cert support')
    nodes=sum(recursive(p,z['pocklington_certs_gt64'][str(p)]) for p in large)
    need((len(primes),len(small),len(large),nodes)==(90,79,11,100),'counts')
    # Direct witness enumeration from both finite disjoint ledgers, using pinned W84 results.
    p=b/'wave84/review/roots/t05_live.json'
    need(sha(p)==pins[str(p.relative_to(b))],'root report pin')
    T=read(p)['ledgers_separated']; identities=set(); parts={};covers=[]
    for label,expected in [('specialization_78_partition',(74,4,0)),('exceptions_8_partition',(4,4,0))]:
        P=T[label]; keys=('proven_inconsistent','genuine_local_cover','undecided')
        need(tuple(len(P[f]) for f in keys)==expected,'partition counts')
        for f in keys:
            for r in P[f]:
                k=key(r);need(k not in identities,'duplicate root identity');identities.add(k)
                if f!='genuine_local_cover':continue
                sh,q,m=k; z=r['witness']; A,B,C,D=[set(z[t]) for t in 'ABCD']
                need(tuple(map(len,(A,B,C,D)))==sh and all(len(z[t])==len(set(z[t])) for t in 'ABCD'),'support sizes')
                need(all(0<=x<q for Y in (A,B,C,D) for x in Y),'range')
                cnt=Counter(((i+j)%q in C,(i+m*j)%q in D) for i in A for j in B)
                need(cnt[(False,False)]==0,'not cover')
                need([cnt[(True,False)],cnt[(False,True)],cnt[(True,True)]]==[z['sum_only'],z['diff_only'],z['both']],'witness count mismatch')
                covers.append({'shape':sh,'q':q,'m':m,'pairs':len(A)*len(B),'uncovered':0})
        parts[label]=list(expected)
    need(len(identities)==86,'disjoint ledgers')
    A=set(range(-4,5))-{0};B=set(range(-5,6));C={0,1,-1,2,-2,3,-3,4,-4,6,-6,8,-8};D={-3,-1,1,3}
    need(all(x+y in C or x-y in D for x in A for y in B),'integer witness')
    result={'status':'PASS','head':head,'manifests_verified':manifests,'certificates':{'rows':45,'small':len(small),'large':len(large),'primes':len(primes),'recursive_nodes':nodes},'finite_partition_counts':parts,'distinct_keys':len(identities),'direct_covers':covers,'direct_cover_pairs':sum(r['pairs'] for r in covers),'integer_cover_pairs':len(A)*len(B)}
    a.out.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result))
if __name__=='__main__':main()
