import importlib.util,pathlib,json,tempfile
ROOT=pathlib.Path(__file__).resolve().parent
SRC=ROOT.parents[1]/'src'
spec=importlib.util.spec_from_file_location('w105h3',SRC/'w105_h3_all48_failclosed_v3.py')
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
cases={'empty_list':[],'empty_object':{},'bad_row_49':{'primes':[5],'rows':{'49':[7]}},'row_alias':{'rows':{'1':[5],'01':[7]}},'false_metadata':{'primes':[5],'total_rows':0,'unique_prime_count':999,'source_ledger_sha256':'x'},'composite':{'primes':[143]},'wrong_product':{'primes':[5],'row_32_cofactor_certificate':{'product':'77','factors':['5','7']}},'malformed_certificate':{'primes':[5],'row_32_cofactor_certificate':{'product':77}},'bool':{'primes':[True]}}
out={}
with tempfile.TemporaryDirectory() as td:
 p=pathlib.Path(td)/'case.json'
 for name,data in cases.items():
  p.write_text(json.dumps(data))
  try:
   glob,rows=m.load_and_verify_pinned_support(p)
   out[name]={'accepted':True,'global':glob,'rows':rows}
  except (ValueError,TypeError) as e:
   out[name]={'accepted':False,'error':str(e)}
for val in ('NaN','Infinity','-Infinity','0','0.123'):
 try:out['factor_sec='+val]={'result_ms':m.parse_max_factor_ms(val)}
 except Exception as e:out['factor_sec='+val]={'error_type':type(e).__name__}
print(json.dumps(out,indent=2))
