"""Bounded pilot: q=53 base, q=47 final fiber. Run alongside screen_smooth_53."""
from collections import defaultdict
from fractions import Fraction as F
import json, math
from screen_smooth_47 import CERT, REPORT, MAX_E, smooth_orders, peel, residual, discover, require
from screen_smooth_53 import digest, FULL_DIGEST
from verify_smooth_43_exclusion import extract_slope, factor_int
from verify_smooth_47_candidate import RULES, SMALL_MEASURES, TWO_THREE_KILLED, odd_local_caps, small_cap


def build_swapped_base():
    """Pinned 53-smooth core and 47-free weights before q=53 deletion."""
    rows={r['p']:r['e'] for r in json.loads(CERT.read_text())['rows']+json.loads(REPORT.read_text())['new_rows']}
    old_ds=smooth_orders()
    ds=sorted(p*d for p in (53,53**2) for d in old_ds if p*d<=MAX_E)
    by=defaultdict(list)
    for p,e in rows.items(): by[e].append(p)
    for d in ds:
        g=residual(d,by)
        for p in discover(g,d):
            require(p not in rows,'duplicate')
            rows[p]=d; by[d].append(p)
            while g%p==0: g//=p
        require(g==1,'incomplete')
    require(len(ds)==864 and digest(rows)==FULL_DIGEST,'pool digest mismatch')
    core,_=peel(rows)
    old={p:rows[p] for p in core if rows[p]%47}
    killed=TWO_THREE_KILLED | {p for ps,_ in RULES.values() for p in ps}
    caps={q:odd_local_caps(q,tuple(extract_slope(p,old[p],q,1) for p in ids),ray) for q,(ids,ray) in RULES.items()}
    def stripped(p,e):
        if p in killed: return F(0)
        w=F(1)
        for q,k in factor_int(e).items():
            if q==53: require(k==1,'unexpected higher layer')
            elif q in SMALL_MEASURES:
                t=min(k,4 if q==2 else 2)
                w*=small_cap(q,t,extract_slope(p,e,q,t))/q**(k-t)
            else: w*=caps[q][extract_slope(p,e,q,1)]/q**(k-1)
        return w
    w={p:stripped(p,e) for p,e in old.items()}
    normal={p:extract_slope(p,e,53,1) for p,e in old.items() if not e%53}
    spare={(1,i) for i in (18,33,37,40)}
    require(not spare.intersection(normal.values()),'spare normal occupied')
    return rows, core, old, w, normal


def anchored_caps(w, normal, p, r):
    require(p in normal and r in normal and normal[p] != normal[r], 'invalid anchors')
    chosen = {normal[p], normal[r]}
    return {t:F(0) if t in (p,r) else v/(52 if normal[t] in chosen else 53)
            if t in normal else v for t,v in w.items()}


def main():
    _, core, old, w, normal = build_swapped_base()
    A=sum(w[p] for p,e in old.items() if set(factor_int(e))<={2,3})
    # Every tested split bound needs A and B at most one, not only the winner.
    B_upper = sum(v / (52 if p in normal else 1) for p, v in w.items()
                  if math.gcd(old[p], 6) == 1)
    require(0 <= A <= 1 and 0 <= B_upper <= 1, 'split sums may exceed one')
    cost={p:v*(1-A if math.gcd(old[p],6)==1 else 1) for p,v in w.items()}
    H=defaultdict(F)
    for p,n in normal.items(): H[n]+=cost[p]
    baseline=1-sum(cost.values())+sum(H.values())*F(52,53)
    pairs=0; best=None
    for i,p in enumerate(sorted(normal)):
        for r in sorted(normal)[i+1:]:
            n,m=normal[p],normal[r]
            if n==m: continue
            pairs+=1
            L=baseline-(H[n]+H[m])/(52*53)+(cost[p]+cost[r])/52
            if best is None or L>best[0]: best=(L,p,r)
    L,p,r=best
    u=anchored_caps(w, normal, p, r)
    B=sum(v for t,v in u.items() if math.gcd(old[t],6)==1)
    require(0<=A<=1 and 0<=B<=1 and 1-sum(u.values())+A*B==L,'direct replay failed')
    print(f'core={len(core)} old={len(old)} anchors={len(normal)} pairs={pairs} winner={p,r} baseline={baseline} L={L} approx={float(L):.12f} A={A} B={B}')
    # For a fixed winning pair try all bipartitions of active coordinates.
    primes=sorted({q for e in old.values() for q in factor_int(e)})
    masks={t:sum(1<<primes.index(q) for q in factor_int(e)) for t,e in old.items()}
    D=math.lcm(*(v.denominator for v in u.values()))
    z=[0]*(1<<len(primes))
    for t,v in u.items(): z[masks[t]]+=v.numerator*(D//v.denominator)
    N=len(z); full=N-1
    for i in range(len(primes)):
        bit=1<<i
        for m in range(N):
            if m&bit: z[m]+=z[m^bit]
    best2=max((z[m]*z[full^m],m) for m in range(1,N//2) if z[m]<=D and z[full^m]<=D)
    _,m=best2; L2=1-F(z[full],D)+F(best2[0],D*D)
    left = sum(v for t, v in u.items() if masks[t] & m == masks[t])
    right = sum(v for t, v in u.items() if masks[t] & (full ^ m) == masks[t])
    require(0 <= left <= 1 and 0 <= right <= 1 and 1 - sum(u.values()) + left * right == L2,
            'direct replay of optimized split failed')
    print(f'best partition={tuple(q for i,q in enumerate(primes) if m&(1<<i))} L2={L2} approx={float(L2):.12f}')
    require((len(core),len(old),len(normal),pairs,p,r)==(2399,2215,154,11537,107,743),'unexpected winning anchors')
    require(L==F(-476381574762476724059163548762677,76578244795241149737541979934720000),'fixed split mismatch')
    require(L2==F(-246880064842148008902535669790572109,62241095630798778925568842580275200000),'optimized split mismatch')
    return L2

if __name__=='__main__': main()
