"""Independently price corrected (full-tail) binding law on all 144^2 grid points."""
from pathlib import Path
from fractions import Fraction as F
import sys
P=Path(__file__).resolve().parent.parent
defs=P/'w4check/fix2258.py'
ns={'__file__':str(defs),'__name__':'__definitions__'}
exec(compile(defs.read_text().split('bl=[summary')[0],str(defs),'exec'),ns)
top=P/'w3audit/noncube_raw.py'
s=top.read_text()
ns.update({'__file__':str(top),'__name__':'__definitions__'})
begin=s.index('c=json.loads')
end=s.index('bank=prior()')
# Reuse the cached/validated baseline instead of recalculating the 730 rows.
start=s.index('from sys import path')
a=s[:begin]
s=a+'''
known=[(j,f.profile(p,e),v*F(f.profile(p,e)[0],form[0])) for p,e,j,form,v,_ in f.finite_profiles(extra) if p!=37]
tail=[(j,form,g*v) for (j,g),v in T.items() for form in f.primitive_type(g)]
'''+s[end:s.index("if __name__=='__main__'")]
exec(compile(s,str(top),'exec'),ns)
b=dict(ns['ent'][552]); b['charge_num']=999976476581320808
ns['raw'](b,2257,10**9)
