from pathlib import Path
import importlib.util
from collections import defaultdict
from fractions import Fraction
import subprocess,hashlib
R=Path(__file__).resolve().parents[3]
p=R/'w17audit/deliver/check_cube_rows.py'
sp=importlib.util.spec_from_file_location('audit_cube_rows',p);mod=importlib.util.module_from_spec(sp);sp.loader.exec_module(mod)
root=R/'w17audit'
c=mod.load(mod.one(root/'w16','cert_cube_universal_200k_complete.json'))
rows=mod.rows(c['verified_primes_40k_200k'],200000)
caps=mod.caps(R.parent/'wave12-audit/inputs/dependencies/mod36/order35000_pool.txt')
spf=mod.sieve_spf(200000)
tail={tuple(map(int,k.split(','))):Fraction(v['value']) for k,v in c['exact_tail_200k'].items()}
orders=set()
for e in range(40001,200001):
 k,n,d=mod.keyscores(e,caps,spf);t=tail[k]
 if n*t.denominator>d*t.numerator:orders.add(e)
mod.need(len(orders)==70700,'wrong count')
mod.need(all(e in orders for e in rows.values()),'prime outside exceptional group')
g=defaultdict(list)
for p,e in rows.items(): g[e].append(p)
out=Path(__file__).with_name('prior_70700_orders.txt')
out.write_text(''.join(' '.join(map(str,[e,len(g[e]),*sorted(g[e])]))+'\n' for e in sorted(orders)))
print('Fresh exact old exceptions',len(orders),len(rows),hashlib.sha256(out.read_bytes()).hexdigest(),flush=True)
subprocess.run([str(Path(__file__).with_name('cof')),str(out),'2'],check=True)
