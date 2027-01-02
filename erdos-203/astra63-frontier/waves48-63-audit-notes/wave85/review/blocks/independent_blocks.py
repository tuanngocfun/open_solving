#!/usr/bin/env python3
"""Independent finite-field row-rank criterion and exact disjoint block packing."""
import argparse, collections, functools, hashlib, itertools, json, math, pathlib, subprocess
from fractions import Fraction
F=Fraction

def need(x,msg):
    if not x: raise ValueError(msg)

@functools.lru_cache(None)
def factors(n):
    out=[]
    for p in range(2,math.isqrt(n)+1):
        if p*p>n: break
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
    if n>1: out.append(n)
    return tuple(out)

@functools.lru_cache(None)
def character(p,e,ell):
    # Nonzero member of order ell among 2^(e/ell), 3^(e/ell).
    a,b=pow(2,e//ell,p),pow(3,e//ell,p)
    t=a if a!=1 else b
    need(t!=1 and pow(t,ell,p)==1, "nonprimitive character")
    cur=1; x=y=None
    for i in range(ell):
        if cur==a:x=i
        if cur==b:y=i
        if x is not None and y is not None:break
        cur=cur*t%p
    need(x is not None and y is not None,"character missing")
    return x,y

@functools.lru_cache(None)
def valid_group(items):
    rows=collections.defaultdict(list)
    for p,e in items:
        for ell in factors(e):
            rows[ell].append(character(p,e,ell))
    for ell,lst in rows.items():
        if len(lst)>2:return False
        if len(lst)==2:
            (a,b),(c,d)=lst
            if (a*d-b*c)%ell==0:return False
    return True

def saving(items):
    return sum((F(1,e) for p,e in items),F(0))-1+math.prod(F(e-1,e) for p,e in items)

def load_census(repo):
    base=repo/'erdos-203/astra63-frontier/waves48-63-audit-notes'
    shards={}
    for s in (17,18,19):
        for x in (base/'wave67/provenance-w64/selected/wave_64/w64_s3/replay_inputs'/f's{s}_ge100.txt').read_text().split():
            L=int(x);need(L not in shards,"duplicate L");shards[L]=s
    need(len(shards)==557,"count")
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        exe=pathlib.Path(td)/'census'
        subprocess.run(['g++','-O2','-std=c++17',str(base/'wave84/review/ge100/ge100_census.cpp'),'-o',str(exe)],check=True)
        data=subprocess.check_output([str(exe),'22000000',*map(str,sorted(shards))])
    need(hashlib.sha256(data).hexdigest()=="fb4a38d4c2ec762c3d828cf65b6fc729b60d813012f7e422bbf1f35e8df8aa8d","census pin")
    rows=collections.defaultdict(dict)
    for r in data.splitlines():
        L,p,e=map(int,r.split());need(p not in rows[L] and L%e==0,"invalid census")
        rows[L][p]=e
    need(sum(map(len,rows.values()))==49240,"census incidence count")
    independent=json.loads((base/'wave84/review/ge100/independent.json').read_text())
    old_ids={r['L'] for r in independent['certified_rows']} | {r['L'] for r in independent['promoted']}
    need(len(old_ids)==25 and old_ids<=shards.keys(),"prior cohort")
    return rows,shards,old_ids

def groups(top,maxsize):
    G=[]
    for n in range(2,maxsize+1):
        for ids in itertools.combinations(range(len(top)),n):
            items=tuple(top[i] for i in ids)
            if valid_group(items):
                G.append((sum(1<<i for i in ids),saving(items),ids))
    return G

def greedy(group):
    used=0;res=F(0)
    for mask,w,_ in sorted(group,key=lambda x:(-x[1],x[2])):
        if not(mask&used):
            used|=mask;res+=w
    return res

def exact(top,G):
    # Integer weights, factor LCM per distinct denominators; recurse pivot and admissible groups.
    S=math.lcm(*(w.denominator for m,w,ids in G))
    byfirst=[[] for _ in top]
    for m,w,ids in G:
        byfirst[ids[0]].append((m,int(w*S),ids))
    pick={}
    @functools.lru_cache(None)
    def rec(mask):
        if not mask:return 0
        b=mask&-mask;i=b.bit_length()-1;rem=mask^b
        best=rec(rem);chosen=0
        for gm,w,ids in byfirst[i]:
            if mask&gm==gm:
                s=w+rec(mask^gm)
                if s>best:best=s;chosen=gm
        pick[mask]=chosen
        return best
    mask=(1<<len(top))-1;total=F(rec(mask),S);witness=[]
    gd={m:(w,ids) for m,w,ids in G}
    while mask:
        m=pick[mask]
        if m:
            w,ids=gd[m]
            witness.append({'primes':[top[i][0] for i in ids],'orders':[top[i][1] for i in ids],'saving':str(w)})
            mask^=m
        else:mask^=mask&-mask
    return total,witness

def mass(row):return sum((F(1,e) for e in row.values()),F(0))

def verify_live(doc,rows,shards,hard):
    B=doc['checks']['part_b_disjoint_blocks']
    tested=set(); examples=[]
    for row in B['flipped_targets']:
        L=row['L'];need(L in hard and L not in tested, "not distinct hard target");tested.add(L)
        need(row['shard']==shards[L],"shard mismatch")
        used=set();charge=F(0);top16=set(sorted(rows[L],key=lambda p:(rows[L][p],p))[:16])
        for block in row['witness_blocks']:
            ps=block['primes'];es=block['orders'];need(len(ps)==len(es)==block['size'] and 2<=len(ps)<=4,"bad shape")
            need(len(set(ps))==len(ps) and not (used&set(ps)),"bad disjointness")
            need(set(ps)<=top16 and all(rows[L][p]==e for p,e in zip(ps,es)),"wrong prime/order")
            items=tuple(zip(ps,es));need(valid_group(items),"rank failure");s=saving(items);need(s==F(block['saving']),"saving")
            used.update(ps);charge+=s
        net=mass(rows[L])-charge
        need(net==F(row['block_net']) and net<1 and 1-net==F(row['block_margin']),"wrong net")
        need(mass(rows[L])==F(row['mass']),"mass mismatch")
        examples.append({'L':L,'net':str(net)})
    need(len(tested)==B['flipped_by_disjoint_blocks']==101,"count")
    return examples

def main():
    a=argparse.ArgumentParser();a.add_argument('--repo',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);a.add_argument('--live',type=pathlib.Path);a=a.parse_args()
    rows,shards,old=load_census(a.repo)
    hard={};greedy_count=0;pair_flips=0
    for L in sorted(set(shards)-old):
        top=sorted(rows[L].items(),key=lambda x:(x[1],x[0]))[:16];M=mass(rows[L]);G=groups(top,2)
        if M-greedy(G)<1:greedy_count+=1;continue
        val,_=exact(top,G)
        if M-val<1:pair_flips+=1;continue
        hard[L]=(top,M,val,G)
    need((greedy_count,pair_flips,len(hard))==(286,0,246),"partition mismatch")
    results=[];counts=collections.Counter()
    for L,(top,M,val,G) in hard.items():
        full=groups(top,4);n3=sum(len(ids)==3 for _,_,ids in full);n4=sum(len(ids)==4 for _,_,ids in full)
        counts['triples']+=n3;counts['quads']+=n4;counts['targets_triple']+=bool(n3);counts['targets_quad']+=bool(n4)
        w,wit=exact(top,full);net=M-w
        counts['beat_pair']+=w>val
        if net<1:results.append({'L':L,'shard':shards[L],'net':str(net),'margin':str(1-net),'witness':wit})
    need((counts['triples'],counts['quads'],counts['targets_triple'],counts['targets_quad'])==(23515,7398,246,152),"group counts mismatch")
    result={'status':'PASS','scope':'known-only screens, not full GCD exclusions','prior25':len(old),'greedy_positive':greedy_count,'top16_pair_flips':pair_flips,'hard':len(hard),'counts':dict(counts),'exact_pack_flip_count':len(results),'exact_pack_flips':sorted(results,key=lambda r: (-F(r['margin']),r['L']))}
    if a.live and a.live.exists():
        result['source_flips_verified']=verify_live(json.loads(a.live.read_text()),rows,shards,hard)
        result['new_exact_packing_flips']=sorted({r['L'] for r in results}-{r['L'] for r in result['source_flips_verified']})
    a.out.write_text(json.dumps(result,separators=(',',':'))+'\n');print(result['exact_pack_flip_count'],counts)
if __name__=='__main__':main()
