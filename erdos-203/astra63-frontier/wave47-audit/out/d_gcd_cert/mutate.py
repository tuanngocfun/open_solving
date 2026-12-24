#!/usr/bin/env python3
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
from math import gcd
import sys
exe=sys.argv[1] if len(sys.argv)>1 else '/tmp/w46_gcd_cert'
def check(target,rows,ok,method):
    with TemporaryDirectory() as t:
       p=Path(t)
       (p/'target').write_text(target)
       (p/'rows').write_text(rows)
       r=run([exe,p/'target',p/'rows',method],capture_output=True,text=True,timeout=4)
       if (r.returncode==0)!=ok: raise SystemExit(f'unexpected result: {target}, {rows}, {method}, {r}')
for method in ['direct','split']:
    g=gcd(2**12-1,3**12-1)
    h=gcd(2**11-1,3**11-1)
    rows=f'12 {g:x}\n11 {h:x}\n'
    check('12\n11\n',rows,True,method)
    check('12\n11\n',f'12 1\n11 {h:x}\n',False,method) # proper divisor passes divisibility
    check('12\n11\n',f'12 {g*5:x}\n11 {h:x}\n',False,method)
    check('12\n11\n',f'12 {g:x}\n',False,method)
    check('12\n11\n',rows+f'11 {h:x}\n',False,method)
    check('12\n11\n',rows+'8 1\n',False,method)
    check('12\n11\n',rows.replace(f'12 {g:x}',f'12 0{g:x}'),False,method)
    check('12\n12\n11\n',rows,False,method)
    check('12\n11\n',rows.replace(f'12 {g:x}',f'12 {g}'),False,method) # decimal misread as canonical hex
    print(method, '1 positive and 8 mutations pass')
