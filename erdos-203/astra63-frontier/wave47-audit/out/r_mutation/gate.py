"""Semantic checks of bundled evidence; not a proof of the global theorem."""
import argparse,json,itertools,hashlib,re
from pathlib import Path
from fractions import Fraction as F
from collections import Counter

def need(a,why):
    if not a: raise ValueError(why)
def load(p): return json.loads(p.read_text())
def keyed(rows,fn):
    out={}
    for row in rows:
        k=fn(row);need(k not in out,f'duplicate key {k}');out[k]=row
    return out
def one(root,pat):
    r=list(root.glob(pat));need(len(r)==1,f'expected exactly one {pat}');return r[0]
def check_manifest(root):
    rows={}
    for line in (root/'SHA256SUMS.txt').read_text().splitlines():
        digest,name=line.split(maxsplit=1);name=name.strip().lstrip('*')
        need(re.fullmatch('[a-f0-9]{64}',digest) and name not in rows,'bad manifest entry')
        p=root/name
        need(p.resolve().is_relative_to(root.resolve()) and p.is_file() and not p.is_symlink(),'bad path')
        need(hashlib.sha256(p.read_bytes()).hexdigest()==digest,'bad digest '+name)
        rows[name]=digest
    need(set(rows)=={str(p.relative_to(root)) for p in root.rglob('*') if p.is_file() and p.name!='SHA256SUMS.txt'},'manifest coverage')
def canon(sizes,m,q=29):
    vectors=[(1,0),(0,1),(1,1),(1,m)]
    def det(i,j):
        a,b=vectors[i];c,d=vectors[j];return (a*d-b*c)%q
    orb=[]
    for i,j,k,l in itertools.permutations(range(4)):
        ratio=det(i,l)*det(j,k)*pow(det(j,l)*det(i,k)%q,-1,q)%q
        orb.append((sizes[i],sizes[j],sizes[k],sizes[l],ratio))
    return min(orb,key=lambda v:(-v[0],-v[1],-v[2],-v[3],v[4]))
def q29(root,prev):
    a=load(one(root,'W46_S10*/*.json'));b=load(one(prev,'W45_S10*/*.json'))
    need(a['q']==29 and a['N']==56,'q,N')
    oldwit={tuple(r['canon']) for r in b['new_2x_odd_d1_family_witnesses'] if r['in_198_w44_survivors']} | {tuple(r['canon']) for r in b['extra_2xk_single_cycle_witnesses_in_198']}
    old=keyed(b['orbit_records'],lambda r:tuple(r['canon']))
    expected={k for k,r in old.items() if r['status'].startswith('OPEN') and k not in oldwit}
    groups=[keyed(rows,lambda r:tuple(r['canon'])) for rows in (a['m2m4_m6_check']['eliminated'],a['new_witnesses'],a['still_open_orbits'])]
    e,w,o=groups
    need(len(expected)==142 and sum(map(len,groups))==142 and set().union(*groups)==expected,'q29 partition')
    need([len(g) for g in groups]==[29,56,57],'q29 counts')
    need(a['starting_open_from_w45']==142,'starting count')
    for k,r in w.items():
        A,B,C,D=[r[x] for x in ('A_c','B_c','C','D')]
        need(all(len(s)==len(set(s)) and all(type(t) is int and 0<=t<29 for t in s) for s in (A,B,C,D)),'noncanonical line list')
        alpha,beta,c,d,m=r['alpha_beta_c_d_m'] if 'alpha_beta_c_d_m' in r else [29-len(A),29-len(B),*r['rep_c_d_m']]
        need((29-len(A),29-len(B),len(C),len(D))==(alpha,beta,c,d) and m in range(2,29),'witness sizes')
        need(sum(map(len,(A,B,C,D)))==56 and r['N']==56,'line count')
        need(canon([len(A),len(B),len(C),len(D)],m)==k,'witness wrong orbit')
        n=sum(x in A or y in B or (x+y)%29 in C or (x+m*y)%29 in D for x in range(29) for y in range(29))
        need(n==841==r['covered'],'false cover')
    c=Counter(r['family'].replace('2xk','two_xk') for r in w.values());c['total_new_witnesses']=len(w)
    need(dict(c)==a['new_witnesses_summary'],'witness summary')
    for k,r in o.items(): need(r['status']==old[k]['status'],'changed open status')
    for k,r in e.items(): need(old[k]['status']=='OPEN_M2M4_LIVE' and r['m6_e_surviving']==r['m6_h_surviving']==0,'invalid elimination record')
    need(dict(Counter(r['status'] for r in o.values()))==a['still_open_status_breakdown'],'open summary')
    return len(w)
def matrix(root):
    a=load(one(root,'W46_S6*/*.json'))
    cores=['C9_41_73_17','C10_41_73_17_97','C10_41_73_61_17','C11_41_73_61_17_97','C10_41_73_17_577']
    exp=set(itertools.product([1470268800,2940537600,5881075200,4324320000,8648640000],[1000,5000],cores))
    rows=keyed(a['results'],lambda r:(r['L'],r['cut'],r['label']))
    need(set(rows)==exp,'matrix key coverage')
    for (l,c,k),r in rows.items():
        v=lambda k:F(r[k+'_str'])
        need(r['timed_out']==0 and 0<=v('cv_min')<=v('cv_max')<=1,'bad matrix row')
        need(0<=v('res_min')<=min(v('res_w38'),v('res_core')),'residual min')
        need(v('tot_joint_full')==v('known_exact')+v('res_min') and v('margin')==1-v('tot_joint_full'),'forged matrix sum')
        d=F(rows[l,c,cores[0]]['tot_joint_full_str'])-v('tot_joint_full')
        need(v('delta_vs_w45_C9_41_73_17')==d and r['beats_w45_C9_41_73_17']==(d>0),'matrix delta')
    return len(rows)
def census(root):
    p=one(root,'W46_S1_*')
    targets=[int(l) for l in (p/'targets_5m_6m_all.txt').read_text().splitlines()]
    rows=keyed([json.loads(l) for l in (p/'ff_5m_6m_all.jsonl').open()],lambda r:r['L'])
    gcds=keyed([l.split() for l in (p/'gcds_5m_6m_all.txt').open()],lambda r:int(r[0]))
    need(len(targets)==1143 and len(set(targets))==1143 and set(rows)==set(gcds)==set(targets),'census key coverage')
    for k,r in rows.items():
        rr=keyed(r['residual'],lambda x:x['e'])
        need(len(rr)==r['residual_orders'],'residual count')
        for x in rr.values():
            need(k%x['e']==0 and F(x['upper'])==sum(w[1]*F(w[2]) for w in x['weights']),'residual fabricated local total')
        u=F(r['known_upper'])+sum(F(x['upper']) for x in rr.values())
        need(u==F(r['upper']) and u+F(r['deficit'])==1 and 0<=u<1 and r['excluded'] is True,'forged census total')
    return len(rows)
def main():
    p=argparse.ArgumentParser();p.add_argument('wave46',type=Path);p.add_argument('wave45',type=Path);a=p.parse_args()
    check_manifest(a.wave46);check_manifest(a.wave45)
    print('PASS witnesses',q29(a.wave46,a.wave45),'matrix keys',matrix(a.wave46),'census rows',census(a.wave46))
if __name__=='__main__':main()
