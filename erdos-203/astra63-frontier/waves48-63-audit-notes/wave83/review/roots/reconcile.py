#!/usr/bin/env python3
"""Reconcile fresh alternate W82 binomial recurrence with W83 and direct covers."""
import argparse, json, math
from pathlib import Path
from collections import Counter
from itertools import combinations, permutations

def need(c,msg):
    if not c: raise ValueError(msg)

def key(r):return tuple(r['shape']),int(r['q']),int(r['m'])

def get(p): return json.loads(p.read_text())

def det(a,q):
    n=len(a)
    return sum((-1)**sum(i<j and z[i]>z[j] for i in range(n) for j in range(n)) * math.prod(a[i][z[i]] for i in range(n)) for z in permutations(range(n)))%q

def rank(a,q):
    for k in range(min(len(a),len(a[0])),0,-1):
        for ii in combinations(range(len(a)),k):
            for jj in combinations(range(len(a[0])),k):
                if det([[a[i][j] for j in jj] for i in ii],q):return k
    return 0

def coefficient(s,m,q,k,t,ds):
    a,b,c,d=s;u=a-1-k+t+ds[0];v=b-1-t+ds[1];c-=ds[2];d-=ds[3]
    if min(u,v,c,d)<0 or u+v!=c+d:return 0
    return sum(math.comb(c,v-j)*math.comb(d,j)*pow(m,j,q) for j in range(max(0,v-c),min(d,v)+1))%q

def main():
    p=argparse.ArgumentParser();p.add_argument('--repo',required=True);p.add_argument('--dir',required=True);args=p.parse_args()
    out=Path(args.dir);b=Path(args.repo)/'erdos-203/astra63-frontier/waves48-63-audit-notes'
    R=get(out/'t04_live.json'); I=get(out/'independent.json')
    need(R['status']=='PASS' and len(R['checks'])==15 and all(R['checks'].values()),'source checks')
    need(I==get(b/'wave82/review/roots/independent.json'),'independent rerun differs')
    S=get(out/'specialization_roots_fresh.json')
    old=get(b/'wave81/review/council/specialization_roots.json')
    need(len(S['rows'])==len(old['rows'])==78 and Counter(key(r) for r in S['rows'])==Counter(key(r) for r in old['rows']),'specialization root census')
    basekeys={key(r):r['M2_rank'] for r in S['rows']}
    for r in old['rows']:need(basekeys[key(r)]==r['M2_rank'],'root rank mismatch')
    covers=[]; singular=[]; parts=[]; seen=[]
    for source,other in [('specialization_78_partition','specialization78'),('exceptions_8_partition','exceptions8')]:
        Q=R[source];ind={key(r):r for r in I[other]}
        aa=[key(x) for cat in ('proven_inconsistent','genuine_local_cover','undecided') for x in Q[cat]]
        need(len(aa)==len(set(aa))==len(ind)==Q['total'] and set(aa)==set(ind),'coverage reconciliation')
        seen.append(set(aa))
        hist=Counter()
        for r in Q['proven_inconsistent']:
            x=ind[key(r)];hist[str(r['eliminated_at_w'])]+=1
            need(x['nonzero2']==['eliminated',r['eliminated_at_w']],'nonzero v2 elimination')
            need(x['zero2_nonzero3'][0] in ('impossible_nonzero3','eliminated'),'zero v2 v3 nonzero')
            need(r['zero_v2_nonzero_v3']['status']==x['zero2_nonzero3'][0],'zero v2 v3 nonzero mismatch')
            need(x['zero2_zero3'][0] in ('all_roots_zero','nonunique'),'zero moments gap')
            if x['zero2_zero3'][0]=='nonunique':
                need(x['zero2_zero3']==['nonunique',4] and x['zero2_zero3_h4zero']==['all_roots_zero',14] and x['zero2_zero3_h4nonzero']==['eliminated',8],'singular branch gap')
                singular.append({'shape':r['shape'],'q':r['q'],'m':r['m'],'h4_zero':'all_roots_zero','h4_nonzero':'W8'})
            else:need(r['zero_v2_zero_v3']['status']=='all_roots_zero','source zero moments')
        need(dict(hist)==Q['proven_inconsistent_by_weight'],'weight histogram')
        for r in Q['genuine_local_cover']:
            s,q,m=key(r);z=r['witness'];A,B,C,D=[set(z[k]) for k in 'ABCD']
            need([len(z[k]) for k in 'ABCD']==list(s)==[len(y) for y in (A,B,C,D)],'shape')
            need(all(0<=v<q for y in (A,B,C,D) for v in y),'range')
            cnt=Counter(((a+b)%q in C,(a+m*b)%q in D) for a in A for b in B)
            need(cnt[(False,False)]==0,'direct cover fails')
            M=[[coefficient(s,m,q,2,t,tuple(2*(i==j) for i in range(4))) for j in range(4)] for t in range(3)]
            rr=rank(M,q);need(rr==r['M2_rank'],'rank mismatch')
            need([cnt[(True,False)],cnt[(False,True)],cnt[(True,True)]]==[z['sum_only'],z['diff_only'],z['both']],'pair counts')
            covers.append({'shape':list(s),'q':q,'m':m,'rank':rr,'sum_only':cnt[(True,False)],'diff_only':cnt[(False,True)],'both':cnt[(True,True)],'uncovered':0})
        parts.append({'total':len(ind),'eliminated':len(Q['proven_inconsistent']),'covers':len(Q['genuine_local_cover']),'undecided':len(Q['undecided']),'elimination_weights':dict(hist)})
    need(len(covers)==8 and len({key(x) for x in covers})==8,'cover count')
    overlap=seen[0]&seen[1]
    need(len(overlap)==R['reconciliation_summary']['cross_ledger_overlap_count'],'overlap mismatch')
    result={'status':'PASS','source_checks':15,'independent_byte_value_match':True,'fresh_specialization_census':len(basekeys),'partitions':parts,'cross_ledger_overlap':len(overlap),'singular_subbranches':singular,'covers':covers}
    (out/'reconcile.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
