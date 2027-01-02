#!/usr/bin/env python3
"""Demonstrates W68's divisor-only false acceptance on one authentic D1 period.
Usage: python -B -O SCRIPT W68_ENGINE W67_ENGINE W66_PIN W67_CORRECTED
"""
import importlib.util,sys,tempfile,hashlib
from pathlib import Path
from fractions import Fraction

def require(ok,msg):
    if not ok: raise ValueError(msg)
def load(path,name):
    s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
w68,w67,pin,tab=map(Path,sys.argv[1:])
require(hashlib.sha256(pin.read_bytes()).hexdigest()=='52d6329063129985f45be42b182a0f49281ec727be385189f0fda51e5aac0e2c','known pin')
new=load(w68,'w68');old=load(w67,'w67')
header,row,*_=tab.read_text().splitlines();cols=row.split('\t');require(cols[0]=='2430234' and cols[7]=='55123030142539','expected authentic row')
mut=cols.copy();mut[4]='FREE_EQ_1';mut[6]='1';mut[7]='1';mut[8]='-';mut[9]='0';mut[10]='0';mut[11]=cols[3];mut[12]=str(1-Fraction(cols[3]));mut[13]='CLOSED_FREE_EQ_1'
with tempfile.TemporaryDirectory() as td:
    dest=Path(td)/'false_residual.tsv';dest.write_text(header+'\n'+'\t'.join(mut)+'\n')
    result=new.run_replay([('forged','d1_14',dest)],per_track=0,d1_known_pin=pin)
    require(result['exact_gmp']==1,'countermodel no longer accepted')
    print('W68_FALSE_ACCEPTANCE',result,'actual residual',cols[7])
    ctx=old.GmpContext();primes=old.build_primes_upto(5000000)
    authentic=old.verify_d1_14_row(ctx,cols,5000000,primes,False)
    print('W67_AUTHENTIC_PASS',authentic['L'],authentic['correct_bound'])
    try:old.verify_d1_14_row(ctx,mut,5000000,primes,False)
    except ValueError as exc:print('W67_EXACT_REJECT',str(exc))
    else:raise RuntimeError('previous strict verifier failed to reject mutation')
