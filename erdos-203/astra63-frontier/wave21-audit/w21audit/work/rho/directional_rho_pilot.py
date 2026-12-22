"""Sound first-moment deduction on genuine finite rows using direction-specific alpha(H).
Universal rho from full W18 replay; direction-specific decoupled upper bound alpha(H)*D0.
"""
from independent_rho import *
from functools import lru_cache
import runpy
src=next(ROOT.glob('w17audit/w14w15/03*/w15a02*/trackA_exact_alpha.py'))
a=runpy.run_path(str(src))
cap=F(5184,2257)
@lru_cache(None)
def directional(g,h):
    mod2,u,v=g;mod3,x,y=h
    A=mod2.bit_length()-1;B=next(k for k in range(3) if 3**k==mod3)
    rb=rho[A,B]
    if A==B==0:return rb
    surj=[p for p in a['P'] if a['is_surjective_on_line'](p,A,(u,v),B,(x,y))]
    al,_=a['exact_max_survivors_on_line'](A,(u,v),B,(x,y),surj)
    return min(rb,al*cap)
def scarf(mu,second):
    delta=F(3,20)
    x=min(mu,second/(2*delta))
    return (x-delta*x*x/second)/(1-delta)
def main():
    out=[]
    for row,mode in [(r,'combined') for r in a2['rows']]+[(r,'stratified') for r in a3['rows']]:
       q=row['q'];limit=5_000_000 if mode=='combined' else 10_000_000
       _,rs,_=bad_sum(q,limit)
       ded=F(0); n_imp=0
       for p,e,aa,b in rs:
           g=affine_primitive(p,e,2,4);h=affine_primitive(p,e,3,2)
           rb=rho[min(aa,4),min(b,2)];rd=directional(g,h)
           if rd<rb:
               x=e
               for r in ps:
                  if r<q and r>=5:
                     if x%r==0:
                       x//=r
                       while x%r==0:x//=r
               # independent count of odd prior distinct prime support
               w=D**sum(e%r==0 for r in ps if 5<=r<q)/e
               ded+=w*(rb-rd); n_imp+=1
       s2=int(row['exact_ball_qw_rho_hi_S'])-int(row['corr_pos_gcd_w20_lo_S'])-int(row['comb_all_save_lo_S']) if mode=='combined' else int(row['q_d2d4d6_hi_S'])
       mu=int(row['mu_rho_hi_ceil_S'] if mode=='combined' else row['mu_rho_hi_S'])
       newmu=F(mu-floor(ded),S)
       require(newmu>=0,'negative mu')
       old_hi=c(scarf(F(mu,S),F(s2,S)));new_hi=c(scarf(newmu,F(s2,S)))
       print(q,len(rs),n_imp,'mu_ded=',str(float(ded)),'charge save',str((old_hi-new_hi)/S),'cache',directional.cache_info(),flush=True)
       out.append({'q':q,'survivors':len(rs),'improved':n_imp,'ded_floor_S':str(floor(ded)),'old_mu_hi_S':str(mu),'new_mu_hi_S':str(mu-floor(ded)),'old_charge_hi_S':str(old_hi),'new_charge_hi_S':str(new_hi),'new_gain_S':str(old_hi-new_hi)})
    print("total savings =",sum(int(x["new_gain_S"]) for x in out)/S,flush=True)
    (HERE/'directional_rho_pilot.json').write_text(json.dumps({'rows':out,'sum_savings_S':str(sum(int(x['new_gain_S']) for x in out))},indent=2))
if __name__=='__main__':main()
