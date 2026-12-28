#!/usr/bin/env python3
"""Reproduce the bounded public S18 producer replay; never load private queue."""
import argparse, csv, hashlib, pathlib, subprocess, tempfile, time, zipfile
from fractions import Fraction

def need(ok,msg):
    if not ok: raise RuntimeError(msg)
def sha(b): return hashlib.sha256(b).hexdigest()
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--w64',required=True,type=pathlib.Path)
    p.add_argument('--producer',required=True,type=pathlib.Path)
    p.add_argument('--w71-tsv',required=True,type=pathlib.Path)
    a=p.parse_args()
    need(sha(a.producer.read_bytes())=='e4bb272577eb40f7f3f8e8c7c3776b8e4ea5a3dfb37bfa6cdee02ca2b6840ce1','producer pin')
    need(sha(a.w71_tsv.read_bytes())=='6a45fab3614fda22a42d476ceaddf047c9cd46ce638f4b709b8cbaf9833c0b62','W71 public TSV pin')
    with tempfile.TemporaryDirectory() as td:
        t=pathlib.Path(td)
        with zipfile.ZipFile(a.w64) as z:
            for name,member,pin in [('targets.txt','wave_64/w64_s3/replay_inputs/s18_in95_100.txt','5b0aa81ce0b1e36f4a964a427f271656425f379149255a60b815bb0d587ea2bb'),('census.txt','wave_64/w64_s3/replay_inputs/s18_cnt_e.txt','e3c4728f680416e5a9ec5d8d2f86466c1454c7d14204075ea24778c4e789e893')]:
                b=z.read(member); need(sha(b)==pin,name+' pin');(t/name).write_bytes(b)
        subprocess.run(['g++','-O3','-std=c++17',str(a.producer.resolve()),'-o',str(t/'prod'),'-lgmpxx','-lgmp'],check=True)
        ut=subprocess.run([str(t/'prod'),'--unit-test'],capture_output=True,text=True,check=True);need('590/590 PASS' in ut.stdout,'unit tests');print(ut.stdout.splitlines()[-1],flush=True)
        start=time.monotonic(); jobs=[]; shards=[(60,32),(92,32),(124,32),(156,31)]
        try:
            for offset,count in shards:
                f=(t/f'p{offset}.log').open('w')
                proc=subprocess.Popen([str(t/'prod'),str(t/'targets.txt'),str(t/f'o{offset}.tsv'),str(offset),str(count),str(t/'census.txt')],stdout=f,stderr=subprocess.STDOUT)
                jobs.append((offset,count,proc,f))
            for offset,count,proc,f in jobs:
                rc=proc.wait();f.close();print('shard',offset,count,'exit',rc,'seconds',round(time.monotonic()-start,2),flush=True);need(rc==0,'producer');need('mismatches=0' in (t/f'p{offset}.log').read_text(),'producer census mismatch')
        finally:
            for _,_,proc,f in jobs:
                if proc.poll() is None:proc.terminate();proc.wait()
                if not f.closed:f.close()
        rows=[]
        for offset,count in shards:
            with (t/f'o{offset}.tsv').open() as f:rows.extend(csv.DictReader(f,delimiter='\t'))
        with a.w71_tsv.open() as f:expected=list(csv.DictReader(f,delimiter='\t'))
        fields=['L','bits','nz','tcap','qS','qR','qTot','closed','G_hex'];need(len(rows)==len(expected)==127,'counts')
        for x,y in zip(rows,expected):
            need(all(x[k]==y[k] for k in fields),'field mismatch')
            need(Fraction(x['qS'])+Fraction(x['qR'])==Fraction(x['qTot'])<1 and x['closed']=='1','closure')
        print('FRESH PRODUCER: 127/127 rows, 1143/1143 fields, zero mismatches',flush=True)
if __name__=='__main__':main()
