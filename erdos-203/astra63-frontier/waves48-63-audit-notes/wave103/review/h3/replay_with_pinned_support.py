#!/usr/bin/env python3
"""Exact divide-only replay of W103 engine with its independently certified candidate-prime set.
No assertion of unconditional independence: input ledger supplies candidate primes, each division exact.
Requires check_pinned_primes.py PASS first. Usage: python -BO replay_with_pinned_support.py PACKAGE OUTPUT
"""
import sys,json,importlib.util
from pathlib import Path
base=Path(sys.argv[1]);out=Path(sys.argv[2])
spec=importlib.util.spec_from_file_location('w103',base/'w103_h3_all48_repaired_engine.py')
w=importlib.util.module_from_spec(spec);spec.loader.exec_module(w)
ledger=json.loads((base/'w103_h3_all48_ledger.json').read_text())
support=sorted(set(p for r in ledger['rows'] for p in r['bad_primes']))
calls=0
def exact_divide(n,*args,**kwargs):
 global calls
 calls+=1;n=abs(int(n))
 if n<=1:return set(),1
 found=set()
 for p in support:
  if n%p:continue
  found.add(p)
  while n%p==0:n//=p
  if n==1:break
 return found,n
w.strip_and_factor=exact_divide
sys.argv=[str(base/'w103_h3_all48_repaired_engine.py'),'--all','--out',str(out)]
rc=w.main();print(f'exact_division_calls={calls}');sys.exit(rc)
