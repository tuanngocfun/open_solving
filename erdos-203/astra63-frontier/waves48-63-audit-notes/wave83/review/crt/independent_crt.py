#!/usr/bin/env python3
"""Independent finite census and exact low-order projective capacity barriers."""
import argparse, json, math, itertools
from fractions import Fraction
from pathlib import Path

def need(cond,msg):
    if not cond: raise ValueError(msg)

def primes_to(n):
    s=bytearray(b'\1')*(n+1); s[:2]=b'\0\0'
    for i in range(2,math.isqrt(n)+1):
        if s[i]:s[i*i:n+1:i]=b'\0'*((n-i*i)//i+1)
    return [i for i,v in enumerate(s) if v]

def divisors_prime(n,ps):
    out=[]
    for p in ps:
        if p*p>n:break
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
    if n>1:out.append(n)
    return out

def order(x,p,ps):
    e=p-1
    for d in divisors_prime(e,ps):
        while e%d==0 and pow(x,e//d,p)==1:e//=d
    return e

def slope(p,e,q):
    k=e//q; a=pow(2,k,p); b=pow(3,k,p)
    if a==1:
        need(b!=1,'projectively zero')
        return 'inf'
    lookup={pow(a,j,p):str(j) for j in range(q)}
    need(len(lookup)==q,'degenerate alpha')
    return lookup[b]

def strip(g,e,ps):
    # Each remaining prime has joint order exactly e, since every proper
    # divisor of e divides e/d for some prime d|e. Strip full powers.
    for d in divisors_prime(e,ps):
        small=math.gcd(pow(2,e//d)-1,pow(3,e//d)-1)
        while True:
            c=math.gcd(g,small)
            if c==1:break
            g//=c
    return g

def primitive_gcd(e,ps):
    return strip(math.gcd(pow(2,e)-1,pow(3,e)-1),e,ps)

def slope_constraint(m,k):
    if m=='inf':return pow(2,k)-1
    if m=='-1':return pow(6,k)-1
    if m=='0':return pow(3,k)-1
    if m=='1':return pow(3,k)-pow(2,k)
    return abs(pow(3,k)-pow(2,int(m)*k))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--live',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--repo',type=Path,required=True);args=ap.parse_args()
    live=json.loads(args.live.read_text())
    roots=args.repo/'erdos-203/astra63-frontier/waves48-63-audit-notes/wave82/review/roots'
    ledger=json.loads((roots/'t01_replay.json').read_text())
    witnesses=[]
    for k in ['specialization_78_partition','exceptions_8_partition']:
        for row in ledger[k]['genuine_local_cover']:
            witnesses.append((row['shape'],row['q'],row['m'],row['witness']))
    for row in json.loads((roots/'rank2_search.json').read_text()):
        witnesses.append((row['shape'],row['q'],row['m'],row))
    keys=set()
    for shape,q,m,w in witnesses:
        key=tuple(shape),q,m
        need(key not in keys,'duplicate witness key')
        keys.add(key)
        a,b,c,d=[set(w[k]) for k in 'ABCD']
        need(tuple(map(len,(a,b,c,d)))==tuple(shape) and all(0<=x<q for x in a|b|c|d),'invalid cover cardinality')
        need(all(((x+y)%q in c or (x+m*y)%q in d) for x in a for y in b),'finite witness failure')
    need(len(keys)==8,'witness count')
    AR=(13,17,19,23,29)
    ps=primes_to(200000)
    census={}
    minima={}
    for q in AR:
        labels=[str(i) for i in range(q)]+['inf']; groups={m:[] for m in labels}
        eligible=[p for p in ps if p>=5 and (p-1)%q==0]
        for p in eligible:
            e=math.lcm(order(2,p,ps),order(3,p,ps))
            if e%q==0:groups[slope(p,e,q)].append((e,p))
        if q!=29:
            old=live['prime_label_joint_order_bridge']['by_q'][str(q)]
            need({m:len(rows) for m,rows in groups.items()}==old['slope_counts'],f'count {q}')
            need(len(eligible)==old['primes_q_div_p_minus_1'],f'eligible {q}')
        census[str(q)]={'p_minus_1_div_q_count':len(eligible),'e_p_div_q_count':sum(map(len,groups.values())),
           'counts':{m:len(rows) for m,rows in groups.items()},'exact_density':{m:str(sum((Fraction(1,e) for e,p in rows),Fraction(0))) for m,rows in groups.items()},
           'min_observed':{m:list(min(rows)) if rows else None for m,rows in groups.items()}}
        # For four kernel directions, certify global minimal joint order
        # by exact primitive gcd for every smaller positive k; first nonunit
        # primitive/slope gcd proves existence, even without factoring.
        wanted={'inf':'inf','0':'0','1':'1','-1':str(q-1)}
        stops={m:min(e for e,p in groups[z])//q for m,z in wanted.items()}
        out={}; maxk=max(stops.values())
        for k in range(1,maxk+1):
            e=q*k; pg=primitive_gcd(e,ps)
            if pg==1:continue
            for m in wanted:
                if m in out or k>stops[m]:continue
                g=math.gcd(pg,slope_constraint(m,k))
                if g>1:
                    out[m]={'k_min':k,'e_min':e,'support_integer':str(g),'min_observed_k':stops[m]}
            if len(out)==len(wanted):break
        need(len(out)==len(wanted), f'missing threshold q{q}')
        for m,row in out.items():
            p=int(row['support_integer'])
            need(all(p%d for d in ps if d*d<=p),'support not a prime')
            e=math.lcm(order(2,p,ps),order(3,p,ps))
            need(e==row['e_min'] and slope(p,e,q)==wanted[m], 'exact minimum witness')
            row['prime_witness']=p
        minima[str(q)]=out
    power={}
    for q in AR:
        power[str(q)]={str(r):str(primitive_gcd(q**r,ps)) for r in range(1,4)}
    # independent direct product criterion on tuples: no conversion to integer needed.
    A=(-4,-3,-2,-1,1,2,3,4); B=tuple(range(-5,6));C=(-8,-6,-4,-3,-2,-1,0,1,2,3,4,6,8);D=(-3,-1,1,3)
    signatures={}
    for q in (17,19,23,29):
        sig=[((a+b)%q in {c%q for c in C},(a-b)%q in {d%q for d in D}) for a in A for b in B]
        need(all(c or d for c,d in sig),'cover')
        signatures[q]=sig
    crt=[]
    for q,r in itertools.combinations(signatures,2):
        fails=sum(not ((c1 and c2) or (d1 and d2)) for c1,d1 in signatures[q] for c2,d2 in signatures[r])
        row=next(x for x in live['crt_boundary'] if x['q1']==q and x['q2']==r)
        need(fails==row['naive_product']['failed_pairs'],'crt count')
        crt.append({'q':q,'r':r,'failure_count':fails})
    # For this fixed four-family template on F_q², every prime is assumed
    # q|e_p and projected to one of the prescribed lines. A uniquely
    # covered cell forces enough prime cosets on that line to cover its
    # complete lift fiber, each of normalized conditional mass q/e_p.
    from collections import Counter
    templates={}
    for q in (17,19,23,29):
        aa,bb,cc,dd=({x%q for x in xs} for xs in (A,B,C,D))
        exclusive=Counter()
        support={(m,j) for m,rs in [('0',set(range(q))-aa),('inf',set(range(q))-bb),('1',cc),('-1',dd)] for j in rs}
        for a in range(q):
            for b in range(q):
                lines=[(m,j) for m,j in [('0',a),('inf',b),('1',(a+b)%q),('-1',(a-b)%q)] if (m,j) in support]
                need(bool(lines),'template cover')
                if len(lines)==1:exclusive[lines[0]]+=1
        need(set(exclusive)==support,'non-exclusive template line')
        ecounts=Counter(m for m,j in exclusive)
        lower=sum(n*minima[str(q)][m]['k_min'] for m,n in ecounts.items())
        templates[str(q)]={'mandatory_line_counts':dict(ecounts),'exclusive_cells_by_line':{m+':'+str(j):v for (m,j),v in sorted(exclusive.items())},'minimum_prime_count':lower}
    report={'status':'PASS','census':census,'global_direction_minima':minima,'primitive_prime_power_gcd':power,'crt':crt,'finite_witnesses_verified':len(keys),'template_multiplicity_lower_bounds':templates}
    args.out.write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__':main()
