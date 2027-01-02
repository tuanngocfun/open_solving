"""Reproduce W67 parser findings and verify repaired producer copies.
Usage: python3 test_producers.py --build-dir TMP --w64 W64.zip --w66 W66-unpacked
Compiles source and independent checks. No pyc, output only transient.
Use a fresh build directory. In a checked-out repository, pass --w67-source explicitly.
"""
import argparse, csv, subprocess, zipfile, pathlib, hashlib
from concurrent.futures import ThreadPoolExecutor

p=argparse.ArgumentParser()
p.add_argument('--build-dir',type=pathlib.Path,required=True)
p.add_argument('--w64',type=pathlib.Path,required=True)
p.add_argument('--w66',type=pathlib.Path,required=True)
p.add_argument('--w67-source',type=pathlib.Path,help='Extracted Wave67 source root (defaults to ../unpack)')
a=p.parse_args(); b=a.build_dir.resolve(); b.mkdir(parents=True, exist_ok=True)
w66=a.w66.resolve()
source_dir=pathlib.Path(__file__).resolve().parent
original=(a.w67_source or (source_dir.parent/'unpack'))/'04_issue3_hardened_producers'
if hashlib.sha256(a.w64.read_bytes()).hexdigest() != '8b97000002e34b8475c56a4f8cead1dfb3d6ae3211fdcb2614325e24b017c5a0':
    raise RuntimeError('W64 archive hash mismatch')
for base in ['stage_b_s18','stage_b_s20','gl_bypass_v4']:
    for prefix, src in [('orig',original/(base+'_w67.cpp')),('fixed',source_dir/(base+'_w67_strict.cpp'))]:
        exe=b/(base+'_'+prefix)
        cp=subprocess.run(['g++','-O2','-std=c++17','-Wall','-Wextra','-pthread',str(src),'-lgmpxx','-lgmp','-o',str(exe)], capture_output=True,text=True)
        if cp.returncode or cp.stderr: raise RuntimeError(cp.stderr)
        print('COMPILE PASS',base,prefix,flush=True)

with zipfile.ZipFile(a.w64) as z:
    refs={}
    for n,path in [('s18','wave_64/w64_s3/replay_inputs/s18_cnt_e.txt'),('s20','wave_64/w64_s5/s20_cnt_e.txt')]:
        data=z.read(path)
        refs[n]=b/(n+'_ref.txt'); refs[n].write_bytes(data)
        (b/(n+'_badref.txt')).write_bytes(data+b'bad_tail')
        (b/(n+'_dupref.txt')).write_bytes(data[:data.index(b'\n')+1]+data)
        (b/(n+'_oobref.txt')).write_bytes(b'999999999 1\n'+data)
        (b/(n+'_danglingref.txt')).write_bytes(data+b'4')
        (b/(n+'_voidref.txt')).write_text('')
def run(label,exe,args,out,shouldpass):
    cp=subprocess.run([str(exe),*map(str,args)],capture_output=True,text=True,timeout=180)
    ok=cp.returncode==0 and out.exists() if shouldpass else cp.returncode==2 and not out.exists()
    if not ok:
        raise RuntimeError((label,cp.returncode,out.exists(),cp.stdout[-300:],cp.stderr[-300:]))
    return f'{label}: rc={cp.returncode}; output={out.exists()}'
def fixture(name,content):
    f=b/name; f.write_text(content); return f
one=fixture('one.txt','4\n')
two=fixture('two.txt','4\n6\n')
duplicate=fixture('duplicate.txt','4\n4\n')
empty=fixture('empty.txt','')
bad=fixture('bad.txt','4\nbad')
overflow=fixture('overflow.txt','4\n999999999999999999999999999999999999')
header='L\tknown_sum_ceil\tbest_upper_ceil\tsaving\n'
gl_ok=fixture('gl_ok_new.tsv',header+'4\t0\t0\t0\n')
gl_bad=fixture('gl_bad.tsv',header+'4\t0\t0\t0\n6\t0\t0')
gl_dup=fixture('gl_dup.tsv',header+'4\t0\t0\t0\n4\t0\t0\t0\n')
gl_overflow=fixture('gl_overflow.tsv',header+'4\t0\t0\t0\n6\t0\t0\t99999999999999999999999999999999999999')
gl_head=fixture('gl_head.tsv','TRUNCATED_HEADER\n4\t0\t0\t0\n')
gl_headonly=fixture('gl_headonly.tsv',header)
gl_negative=fixture('gl_negative.tsv',header+'4\t-1\t0\t0\n')
cases=[]
# old 16 regressions, plus expanded malformed cases.
for n in ['s18','s20']:
    e=b/('stage_b_'+n+'_fixed')
    for label,f,start,count,ref in [
        ('missing_input',b/'absent',0,-1,refs[n]),('empty_input',empty,0,-1,refs[n]),('missing_ref',one,0,-1,b/'absent_ref'),
        ('start_oob',one,1,-1,refs[n]),('count_zero',one,0,0,refs[n]),('malformed_token',bad,0,-1,refs[n]),
        ('duplicate_L',duplicate,0,-1,refs[n]),('overflow_last_token',overflow,0,-1,refs[n]),
        ('invalid_start_token',one,'junk',1,refs[n]),('invalid_count_token',one,0,'1junk',refs[n]),
        ('negative_count',one,0,-2,refs[n]),('count_overrequest',two,1,2,refs[n]),('empty_census',one,0,-1,b/(n+'_voidref.txt')),
        ('trailing_bad_census',one,0,-1,b/(n+'_badref.txt')),('dangling_census_token',one,0,-1,b/(n+'_danglingref.txt')),
        ('duplicate_census_index',one,0,-1,b/(n+'_dupref.txt')),('out_of_range_census_index',one,0,-1,b/(n+'_oobref.txt')),
    ]:
        out=b/(n+'_'+label+'_out.tsv')
        cases.append((n+'_'+label,e,[f,out,start,count,ref],out,False))

e=b/'gl_bypass_v4_fixed'
for label,f,P,maxL,threads in [
    ('missing_input',b/'absent_gl',100,100,1),('empty_input',empty,100,100,1),('header_only',gl_headonly,100,100,1),
    ('truncated_row',gl_bad,100,100,1),('duplicate_L',gl_dup,100,100,1),('overflow_last_token',gl_overflow,100,100,1),
    ('wrong_header',gl_head,100,100,1),('negative_unsigned',gl_negative,100,100,1),('zero_threads',gl_ok,100,100,0),
    ('junk_threads',gl_ok,100,100,'1junk'),('cutoff_below_domain',gl_ok,4,5,1),('domain_max_gt_cutoff',gl_ok,100,101,1),
]:
    out=b/('gl_'+label+'_out.tsv')
    cases.append(('gl_'+label,e,[P,maxL,threads,str(f)+':'+str(out)],out,False))
with ThreadPoolExecutor(max_workers=3) as ex:
    for result in ex.map(lambda c:run(*c),cases): print('NEG PASS',result,flush=True)
# Original reproductions: use small valid row, actual reference.
for n in ['s18','s20']:
    e=b/('stage_b_'+n+'_orig')
    out=b/(n+'_original_malformed_start_and_duplicate.tsv')
    print('ORIG FAIL-OPEN',run(n+'_malformed_start_duplicate_L',e,[duplicate,out,'junk',-1,refs[n]],out,True),flush=True)
    rows=list(csv.DictReader(out.open(),delimiter='\t'))
    if [int(r['L']) for r in rows]!=[4,4]: raise RuntimeError('bad reproduction')
# GL is fast: demonstrate original multiple failure modes.
for label,f,threads in [('zero_threads',gl_ok,0),('truncated_final_row',gl_bad,1),('overflow_final_row',gl_overflow,1),('wrong_header',gl_head,1)]:
    out=b/('gl_original_'+label+'.tsv')
    print('ORIG FAIL-OPEN',run(label,b/'gl_bypass_v4_orig',[100,100,threads,str(f)+':'+str(out)],out,True),flush=True)
    print(out.read_text().strip(),flush=True)
# Strict validation on actual W66 rows. compare all except nondeterministic timing.
def exact_rows(file):
    rows=list(csv.DictReader(file.open(),delimiter='\t'))
    return [{k:v for k,v in row.items() if k not in ('dt_s','dt_ms')} for row in rows]
for n,pattern in [('s18','02_issue3_replay_and_s18/s18_regen_in95_10.tsv'),('s20','04_dir2_s20_100_200/s20_sb_w66_batch2_100_200.tsv')]:
    expected=exact_rows(w66/pattern)[:3]
    f=fixture(n+'_actual.txt','\n'.join(r['L'] for r in expected)+'\n')
    out=b/(n+'_actual.tsv')
    print('VALID PASS',run(n+'_actual',b/('stage_b_'+n+'_fixed'),[f,out,0,-1,refs[n]],out,True),flush=True)
    if exact_rows(out)!=expected: raise RuntimeError('valid data mismatch')
    print('EXACT',n,len(expected),'rows,',len(expected)*len(expected[0]),'non-timing fields identical',flush=True)
# GL actual W66 rows: original strip cutoff 5M.
d=w66/'03_dir1_2m_2p5m_14col'
rows=(d/'chunk_2m_w66_250_in.tsv').read_text().splitlines()
f=fixture('gl_actual.tsv','\n'.join(rows[:4])+'\n')
out=b/'gl_actual_out.tsv'
print('VALID PASS',run('gl_actual',b/'gl_bypass_v4_fixed',[5000000,2500000,2,str(f)+':'+str(out)],out,True),flush=True)
if exact_rows(out)!=exact_rows(d/'gl_2M_2p5M_w66_250_raw.tsv')[:3]: raise RuntimeError('GL valid data mismatch')
print('EXACT GL 3 rows, 21 non-timing fields identical',flush=True)
cp=subprocess.run([str(b/'stage_b_s18_fixed'),'--unit-test'],capture_output=True,text=True,timeout=180)
if cp.returncode or '590/590 PASS' not in cp.stdout: raise RuntimeError('S18 unit failure')
print(cp.stdout.splitlines()[-1],flush=True)
print(f'TOTAL negative={len(cases)}; valid rows=9; S18 tests=590',flush=True)
