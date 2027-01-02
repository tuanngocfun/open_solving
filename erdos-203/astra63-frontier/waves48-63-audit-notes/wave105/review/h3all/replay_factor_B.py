"""Re-run source in nonoptimized mode while independently checking factor supports."""
import pathlib,sys,importlib.util,json
ROOT=pathlib.Path(__file__).resolve().parent
SRC=ROOT.parents[1]/'src'
spec=importlib.util.spec_from_file_location('source_h3',SRC/'w105_h3_all48_failclosed_v3.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
base=m.strip_and_factor
observed=[]
def check(n,*a,**kw):
 ps,cof=base(n,*a,**kw)
 residue=abs(int(n)); mult={}
 if residue>1:
  for p in sorted(ps):
   v=0
   while residue%p==0:
    residue//=p;v+=1
   if not v:raise RuntimeError(('nonfactor',p,n))
   mult[str(p)]=v
  if residue!=cof:raise RuntimeError(('residue mismatch',residue,cof))
  if residue!=1:raise RuntimeError(('unfactored',residue))
 elif ps or cof!=1:raise RuntimeError('basecase malformed')
 observed.append({'n':str(n),'valuations':mult,'remaining':str(cof)})
 return ps,cof
m.strip_and_factor=check
sys.argv=[str(spec.origin),'--all','--pinned-support',str(SRC/'w104_h3_pinned_support_48.json'),'--no-external-factor','--out',str(ROOT/'all48_B.json')]
result=m.main()
(ROOT/'factor_observations.json').write_text(json.dumps(observed,indent=2))
print('FACTOR INPUTS',len(observed))
raise SystemExit(result)
