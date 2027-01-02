import argparse, json, math, itertools, time
from collections import Counter
from pathlib import Path
def primes300():
    # all G(e), exact trial division. Each residual <=6553 for this cap.
    out={}
    for e in range(1,301):
        x=math.gcd((1<<e)-1,3**e-1)
        d=5
        while d*d<=x:
            if x%d==0:
                out.setdefault(d,e)
                while x%d==0:x//=d
            d+=2
        if x>1:out.setdefault(x,e)
    if len(out)!=82 or max(out)!=6553:raise RuntimeError('census mismatch')
    return sorted(out.items(),key=lambda a:(a[1],a[0]))
def fibres(n,c,ps):
    masks={}
    for p in ps:
        a=[pow(2,i,p) for i in range((n+c-1)//c)]
        b=[pow(3,i,p) for i in range(c)]
        d={}
        for i in range(n):
            k=a[i//c]*b[i%c]%p
            d[k]=d.get(k,0)|(1<<i)
        masks[p]=sorted(((v.bit_count(),v) for v in d.values()),reverse=True)
    return masks
def best(r, f):
    if not r:return 0
    m=1 # each remaining point belongs to one nonzero fibre
    for k,v in f:
        if k<=m:break
        w=(r&v).bit_count()
        if w>m:m=w
    return m
def exact(n,c,M,extra=(),target=None,pool=None):
    ps=[p for p,e in primes300() if e<=M] if pool is None else sorted(pool)
    centers=(5,7,11,13)
    leaves=[p for p in ps if p not in centers]
    f=fibres(n,c,ps)
    full=(1<<n)-1
    states=[]
    for us in itertools.product(*[[0]+[v for _,v in f[p]] for p in centers]):
        u=us[0]|us[1]|us[2]|us[3];r=full^u
        score=u.bit_count()+sum(best(r,f[p]) for p in leaves)
        states.append((score,u))
    B=max(s for s,u in states)
    info={'n':n,'cols':c,'M':M,'population':len(ps),'base_centers':centers,'base_B':B,'base_states':len(states)}
    if not extra:return info
    # Exact branch-and-bound over added center assignments; base relaxation
    # remains valid upper bound for each branch as union cannot exceed sum.
    rest=[p for p in leaves if p not in extra]
    stack=sorted(states,reverse=True)
    incumbent=0; evaluated=0; skipped=0; best_w=None; expansion=0
    def rec(u,rest_extra,available):
        nonlocal incumbent,evaluated,best_w,skipped,expansion
        r=full^u
        upper=u.bit_count()+sum(best(r,f[p]) for p in available)
        if upper<=incumbent:
            skipped+=1;return
        if not rest_extra:
            evaluated+=1
            incumbent=upper
            best_w=u
            return
        p=rest_extra[0]
        rem=[q for q in available if q!=p]
        opts=sorted(set(u|v for _,v in f[p])|{u},key=int.bit_count,reverse=True)
        expansion+=len(opts)
        for v in opts:rec(v,rest_extra[1:],rem)
    for score,u in stack:
        if score<=incumbent:break
        rec(u,list(extra),leaves)
    return info|{'extra':extra,'B':incumbent,'expanded':expansion,'terminal_improvements':evaluated,'pruned':skipped}
def main():
    a=argparse.ArgumentParser();a.add_argument('--n',type=int,default=2000);a.add_argument('--cols',type=int,nargs='+',default=[45,50]);a.add_argument('--M',type=int,nargs='+',default=[120]);a.add_argument('--extra',type=int,nargs='*',default=[]);a.add_argument('--out',required=True);args=a.parse_args()
    t=time.monotonic();rows=[]
    for m in args.M:
        for c in args.cols:
            row=exact(args.n,c,m,tuple(args.extra)); rows.append(row)
            print(row, time.monotonic()-t,flush=True)
            Path(args.out).write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':main()
