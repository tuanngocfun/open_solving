#!/usr/bin/env python3
"""Independent static-envelope arithmetic and archived-source check. No imports from producer."""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt,comb
import json, sys, hashlib
S=10**24
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]
D=HERE.parent
B=ROOT/'w28audit/bundles'
Q0=211; END=15187; X=50_000_000; OLD=F(3,20)
C=F(11770945995591419762,420616723037386655)
W=F(509513958059491394227440,S)
R=F(1700544250009601808535929289507735377530934642848018843574751505131,1726207104121829035978029298918159537654372180562819544805529615884)
def need(b,m):
    if not b: raise ValueError(m)
def ceil(x): return -(-x.numerator//x.denominator)
def load(p):return json.loads(p.read_text())
def readrows(p,k='rows'):
    seq=load(p)[k];d={r['q']:r for r in seq};need(len(d)==len(seq),f'duplicate q {p}');return d
LEDGER=load(D/'perprime_ledger.json')
DELTAS={r['q']:F(r['delta']) for r in LEDGER['rows']}
def d(q):return OLD if q<Q0 else DELTAS[q] if q<END else F(37,100)
def coef(q,delta):
    if q>=500: return 1/(4*delta*(1-delta))
    # Independent brute force over a certified finite set; for n>=2q+2
    # numerator grows linearly but denominator grows quadratically, and successive differences negative.
    return max((n-q*delta)*q/(2*(1-delta)*comb(n,2)) for n in range(2,2*q+3))
def prime_sieve(n):
    # Odd-only independent sieve. index k represents 2*k+1.
    sieve=bytearray(b'\1')*((n+1)//2);sieve[0]=0
    for p in range(3,isqrt(n)+1,2):
        if sieve[p//2]:
            k=p*p//2
            sieve[k::p]=b'\0'*((len(sieve)-1-k)//p+1)
    yield 2
    k=sieve.find(1)
    while k!=-1:
        yield 2*k+1;k=sieve.find(1,k+1)
def source_data():
    s9=load(D/'inputs/w30_s9_cross_upper_tighten_results.json')
    archived={}
    old_selected={}
    # Seven q211..241: raw C2 bound, ignoring invalid minimum.
    p=next((B/'wave27').glob('w27b04*results.json'))
    w27=readrows(p)
    for r in s9['rows_w27b04']:
        q=r['q'];m=w27[q]['m2_decomposition']
        bad=int(m['corr_pg_30M_lo_S']);cross=int(r['cross_ub30_S'])
        corr=max(bad*17//20, max(0,bad-cross))
        v=int(m['qw_mb_hi_S'])-corr-max(int(m['comb_mb_all_save_lo_S']),int(m['diag_gen_mb_lo_S']))
        st=ceil(v*coef(q,OLD)); need(st==int(r['new_raw_S']),f'raw W27 {q}')
        archived[q]=(v,st); old_selected[q]=int(r['new_sel_S'])
    # 42 q251..499: rebuild direct raw from actual W28 archive (including restored three minima).
    w28={}
    for p in sorted((B/'wave28').glob('w28c0[1234]*results.json')):
        w28.update(readrows(p))
    for r in s9['rows_w28c']:
        q=r['q'];m=w28[q]['m2_decomposition']
        corr=max(0,int(m['corr_pg_30M_lo_S'])-int(r['cross_ub30_S']))
        v=int(m['qw_mb_hi_S'])-corr-max(int(m['comb_mb_all_save_lo_S']),int(m['diag_gen_mb_lo_S']))
        st=ceil(v*coef(q,OLD)); need(min(st,int(r['w24_S']))==int(r['sel_30_cross_S']),f'raw W28 {q}')
        archived[q]=(v,st);old_selected[q]=int(r['sel_30_cross_S'])
    # 208 q503..1999: use raw corrected cross values, check every winner is cross-upper.
    w23={}
    for sub,key,j in [('W23B-02_500_1000','rows','corr_d2d6_lo_S'),('W23B-03_1000_2000','rows_1000_2000','corr_pos_gcd_lo_S')]:
        p=next((B/'wave23'/sub).glob('*results.json'))
        for q,r in readrows(p,key).items():w23[q]=(r,j)
    for r in s9['rows_w24a03']:
        q=r['q'];m,j=w23[q]
        bad=int(m[j]);corr=max(bad*17//20,max(0,bad-int(r['cross_ub_S'])))
        v=int(m['ball_qw_rho_hi_S'])-corr-int(m['comb_aff_dir_save_lo_S'])
        st=ceil(v*coef(q,OLD));need(st==int(r['stg_cross_S'])==int(r['new_sel_S']) and r['winner']=='cross_upper',f'W23 {q}')
        archived[q]=(v,st);old_selected[q]=st
    # 1469 DFT q2003..15173: read explicit moment and rederive each correction.
    rows1=readrows(D/'inputs/w24c01_head_dft_2000_6000_results.json','rows_2000_6000')
    rows2=readrows(D/'inputs/w24c02_head_dft_6000_15187_results.json','rows_6000_15187')
    for q,r in {**rows1,**rows2}.items():
        if q in rows1:
            v=int(r['modelb_q_final_hi_S']);st=int(r['modelb_stg_fin_hi_S']);sv=int(r['save_pre_lo_S'])
            net=int(r['dft_H_lo_S'])-int(r['corr_35_sym_hi_S'])-int(r['aff_save_lo_S'])
        else:
            v=int(r['w24c02_q_final_hi_S']);st=int(r['w24c02_stg_fin_hi_S']);sv=int(r['save_pre_lo_new_S'])
            net=int(r['dft_H_lo_S'])-int(r['C_rho_35_hi_S'])-int(r['aff_save_lo_S'])
        need(sv==max(0,(3*net)//20),f'W24 correction {q}')
        need(v==int(r['w19a04_q_final_hi_S'])-sv and st==ceil(v*coef(q,OLD)),f'W24 raw {q}')
        archived[q]=(v,st);old_selected[q]=st
    restored={q:st for q,(m,st) in archived.items() if st!=old_selected[q]}
    need(restored=={211:9763858274194327567520,257:7808503971198671319505,317:6496919937694606595376,389:5357180857703250679249},f'restored {restored}')
    print('restored all 4 invalid minima from archived moment decompositions',restored,flush=True)
    return archived
def main():
    ledger=LEDGER; seq=ledger['rows'];rows={r['q']:r for r in seq}
    need(len(rows)==len(seq)==1726,'row bijection count')
    archive=source_data()
    need(set(rows)==set(archive),'archive ledger bijection')
    oldlo=newhi=S;oldsum=newsum=delta_sum=raw=0;seen=[];pc=0
    max_mdiff=0
    for q in prime_sieve(X):
        pc+=1
        if q<5:continue
        if q<END:
            if q>=Q0:
                seen.append(q)
                need(F(3,20)<=d(q)<F(1,2),f'delta range {q}')
                r=rows[q];m0,st=archive[q];c0=coef(q,OLD);cn=coef(q,d(q))
                m=m0 if q>=2003 else ceil(F(st)/c0)
                need(m>=m0 and r['old_moment_S']==m and r['old_stage_S']==st,f'old bound {q}')
                max_mdiff=max(max_mdiff,m-m0)
                need(F(r['new_charge'])==cn,f'charge {q}')
                need(r['old_product_lower_S']==oldlo and r['new_product_upper_S']==newhi,f'products {q}')
                inc=ceil(C*W*F(newhi-oldlo,(q-1)**2));new=ceil(cn*(m+inc))
                need(r['positive_increment_S']==inc and r['new_stage_S']==new,f'row repricing {q}')
                oldsum+=st;newsum+=new;delta_sum+=inc
            # direct rational local factors
            fo=1+F(20,17)*F(3*q-1,(q-1)**2)
            fn=1+F(1,1)/(1-d(q))*F(3*q-1,(q-1)**2)
            t=oldlo*fo;oldlo=t.numerator//t.denominator;newhi=ceil(newhi*fn)
        else:
            den=(q-1)**2
            raw+=(newhi+den-1)//den
            # F(q,4/3) = [(3(q-1)^2+4(3q-1)]/[3(q-1)^2]
            num=63*den+100*(3*q-1);den*=63
            newhi=(newhi*num+den-1)//den
    need(pc==3001134,'prime count')
    need(seen==[r['q'] for r in seq],'ascending prime row bijection')
    need(11**17<50_000_000*4**17,'log bound')
    integ=F(1,X)*sum(F(c,17**k) for k,c in enumerate((1,5,20,60,120,120)))
    rem=ceil(newhi*F(579,577)**5*F(X,X-1)**2*integ)
    suf=ceil(C*W*R/(4*d(END)*(1-d(END)))*(raw+rem))
    globalb=2323833265210098180870209-oldsum-93516988932662953481898+newsum+suf
    for expected,n in [(ledger['oldstage'],oldsum),(ledger['finite'],newsum),(ledger['inc'],delta_sum),(ledger['suffix']['raw'],raw),(ledger['suffix']['remainder'],rem),(ledger['suffix']['charge'],suf),(ledger['suffix']['product_end'],newhi),(ledger['global_conditional'],globalb)]:
        need(n==expected,f'result {n} != {expected}')
    need(globalb==2100755294792011574053623,'W35 direct exact total')
    need(0<=5-3*F(100,63) and 10>=2*F(100,63),'binomial majorant coefficients')
    print(json.dumps(dict(q_rows=len(seen),all_primes=pc,old_stage=oldsum,new_stage=newsum,moment_increment=delta_sum,suffix_raw=raw,tail=rem,suffix=suf,conditional_global=globalb,largest_old_moment_overround=max_mdiff,status='PASS conditional arithmetic + source row binding; not fresh producer proof'),indent=2))
if __name__=='__main__':main()
