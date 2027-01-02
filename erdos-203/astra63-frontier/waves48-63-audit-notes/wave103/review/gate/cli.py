import pathlib,json,subprocess,copy,tempfile,sys
root=pathlib.Path('/tmp/w103audit/input')
r=dict(L=12,n=20,width=2,centers=[5,7],gcd_bit_length=9,prime_count=3,H=11,B_direct=11,min_cost_dp=0,B_from_dp=11,margin=9,strict_ok=True,factors=[{'p':5,'v':1},{'p':7,'v':1},{'p':13,'v':1}])
s=dict(row_count=1,unique_prime_count=3,total_valuation_count=3,min_prime=5,max_prime=13,width_2_count=1,width_3_count=0,min_margin=9,max_margin=9)
orig=dict(certificates=[r],summary=s)
tests=[('valid',{},True),('margin',{'margin':8},False),('H',{'H':12},False),('center duplicate',{'centers':[5,5]},False),('width',{'width':3},False),('factor mismatch',{'factors':[{'p':5,'v':1},{'p':7,'v':1},{'p':13,'v':2}]},False),('wrong fan bound',{'B_direct':10},False),('point-one',{'n':1,'B_direct':0,'H':0,'min_cost_dp':0,'B_from_dp':0,'margin':1},False),('empty shortcut ignored',{'fan_terms':[]},True)]
results=[]
with tempfile.TemporaryDirectory() as td:
 path=pathlib.Path(td)/'fixture.json'
 for mode in ('python','cpp','dual'):
  for name,muts,expect in tests:
   doc=copy.deepcopy(orig);doc['certificates'][0].update(muts)
   path.write_text(json.dumps(doc))
   p=subprocess.run([sys.executable,'-BO',str(root/'w103_hardened_verifier_v3.py'),'--mode',mode,'--gcd-bin','/tmp/w103audit/gcd','--fan-bin','/tmp/w103audit/fan',str(path)],capture_output=True,text=True)
   val=json.loads(p.stdout)
   if (p.returncode==0)!=expect:raise RuntimeError((mode,name,val))
   results.append({'mode':mode,'name':name,'accepted':p.returncode==0,'code':val['code']})
print(json.dumps(results,indent=2))
