import csv, sys, hashlib
from pathlib import Path
from fractions import Fraction
def need(x,msg):
    if not x: raise ValueError(msg)
def read_text_ids(p):
    ids=[int(x) for x in p.read_text().split()]
    need(len(ids)==len(set(ids)), "duplicate periods in "+str(p))
    return ids
def read_tsv(p):
    with p.open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
    ids=[int(r['L']) for r in rows]
    need(len(ids)==len(set(ids)), "duplicate periods in "+str(p))
    return {int(r['L']):r for r in rows}
def compare(a,b,exclude={'dt_ms','dt_s'}):
    need(a.keys()==b.keys(),'period key mismatch')
    for L,r in a.items():
        need({k:v for k,v in r.items() if k not in exclude}=={k:v for k,v in b[L].items() if k not in exclude},f'differing fields L={L}')
    return len(a)
def check_interval(S,lo,hi):
    need(all(lo<L<=hi for L in S),"out-of-range period")
def identical_partition(universe,parts,label):
    allids=set().union(*(set(p) for p in parts))
    need(allids==set(universe) and sum(map(len,parts))==len(allids),label)
    print(label, list(map(len,parts)),sum(map(len,parts)))
if len(sys.argv)!=5:raise SystemExit('usage: verify_partitions.py W64 W65_UNPACK W66_UNPACK OUTPUT_DIR')
w64,w65,w66,out=map(Path,sys.argv[1:]);out.mkdir(parents=True,exist_ok=True)
s58=w64/'wave_58/dir2_w58_s2_s18';s59=w64/'wave_59/dir2_10M_11M_s17_s18_s19';s62=w64/'wave_62/w62_s4_dir2_s18';s63=w64/'wave_63/w63_s5_S18'
target=read_text_ids(s58/'s18_stage_b_targets.txt');capff=read_tsv(s59/'s18_capff_closed.tsv')
geo=read_text_ids(s58/'s18_ge100.txt');in95=read_text_ids(s58/'s18_in95_100.txt')
older=read_tsv(s62/'s18_sb_closed_cumulative_w62.tsv');remain=read_text_ids(s62/'s18_sb_remaining_w62.txt')
newer=read_tsv(s63/'s18_sb_closed_cumulative_w63.tsv');extra=read_tsv(s63/'s18_in95_100_sb_w63.tsv')
need(hashlib.sha256((s62/'s18_sb_remaining_w62.txt').read_bytes()).hexdigest()=='5b77897b4cbaee70dcf1a4e137691a1c73756112352a4456e2a8a7d4ac972d21','W62 remaining pin')
need(len(target)==6227 and len(capff)==2864 and len(older)==2675 and len(newer)==3363 and len(remain)==688 and len(extra)==187 and len(geo)==182,'S18 count')
for group in [target,capff,geo,in95,older,remain,newer,extra]: check_interval(group,10333333,10666666)
identical_partition(target,[capff,older,remain],"S18 SB targets split (capff, earlier SB, W63 residual)")
need(set(newer)==set(older)|set(remain),'W63 closure mismatch')
compare(older,{L:newer[L] for L in older})
need(set(extra)==set(in95),'in95 mismatch')
U=set(range(10333334,10666667))
complement=U-set(target)-set(geo)-set(in95)
identical_partition(U,[complement,capff,newer,extra,geo],"S18 full period identity (StageA/C0 complement, capff, cumulative SB, in95, GE100)")
print('S18 329601 =',len(complement),'+',len(capff),'(not StageA alone). Regeneration target set 688+187=',len(remain)+len(extra))
s18a=read_tsv(w66/'02_issue3_replay_and_s18/s18_regen_in95_10.tsv')
s18b=read_tsv(w66/'02_issue3_replay_and_s18/s18_regen_w63delta_10.tsv')
need(list(s18a)==in95[:10] and list(s18b)==remain[:10],"S18 sample selection mismatch")
compare(s18a,{L:extra[L] for L in s18a})
compare(s18b,{L:newer[L] for L in s18b})
print('S18 20/20 delivered samples match W63 non-timing fields')
with (out/'s18_union_875.tsv').open('w') as f:
    fieldnames=list(next(iter(newer.values())))
    wr=csv.DictWriter(f,delimiter='\t',fieldnames=fieldnames,lineterminator='\n')
    wr.writeheader()
    wr.writerows([newer[L] for L in remain]+[extra[L] for L in in95])
s64=w64/'wave_64/w64_s5'
q=read_text_ids(s64/'s20_sb_queue.txt');r=read_text_ids(s64/'s20_sb_remaining_w64.txt')
w64closed=read_tsv(s64/'s20_sb_w64_closed.tsv');w65closed=read_tsv(w65/'04_dir2_s20_batch1_100/s20_sb_w65_batch1_100.tsv') if (w65/'04_dir2_s20_batch1_100/s20_sb_w65_batch1_100.tsv').exists() else read_tsv(next(w65.glob('04*/s20_sb*tsv')))
bpath=w66/'04_dir2_s20_100_200'
w66closed=read_tsv(bpath/'s20_sb_w66_batch2_100_200.tsv')
supplied=read_text_ids(bpath/'s20_w66_input_100_200.txt')
ge20=read_text_ids(s64/'s20_ge100.txt');in20=read_text_ids(s64/'s20_in95_100.txt')
surv20=read_text_ids(s64/'s20_stage_a_surv.txt')
need(len(q)==6376 and len(r)==6176 and len(w64closed)==200 and len(w65closed)==len(w66closed)==100,'counts S20')
need(list(w65closed)==r[:100] and list(w66closed)==r[100:200]==supplied,'S20 queue selection')
identical_partition(q,[w64closed,w65closed,w66closed,r[200:]],"S20 queue split (W64/W65/W66/rem)")
U=set(range(11000001,11333334));complement=U-set(ge20)-set(in20)-set(surv20)
c0=set(surv20)-set(q)
identical_partition(U,[complement,c0,w64closed,w65closed,w66closed,ge20,in20,r[200:]],"S20 full set partition (StageA,C0,W64,W65,W66,GE,in95,remaining SB)")
need(len(complement)==304490 and len(c0)==22092 and len(ge20)==181 and len(in20)==194 and len(r[200:])==5976,"S20 expected counts")
print('S20 exact ledger identity: closed',len(complement)+len(c0)+len(w64closed)+len(w65closed)+len(w66closed),'remaining',len(ge20)+len(in20)+len(r[200:]))
