import copy,json,sys,subprocess,tempfile
from pathlib import Path
import stock_order_gate as stock
import exact_order_gate as patched
root=Path(__file__).resolve().parent
src=Path(sys.argv[1])
ref=src/'w103_ultra_hp19_pool_5m.tsv'
report=json.loads((src/'track7_crt_density_report.json').read_text())
want={'M':60,'groups':308,'center_states':5005,'worst_U_size':1700}
cases=[]
def run(module,data,expected):
    try:
        result=module.report_contract(data,'density',2190)
        actual='PASS'
        if result['report_computation_independently_verified_by_this_gate'] is not False:
            raise RuntimeError('metadata proof conflation')
    except module.GateError as e:
        actual=e.code
    if actual!=expected:raise RuntimeError([module.__name__,actual,expected])
    return actual
for key,value in want.items():
    for case,mutation,old in [('float',float(value),'PASS'),('string',str(value),'ORDER_GATE_REPORT'),('bool',True,'ORDER_GATE_REPORT'),('wrong',value+1,'ORDER_GATE_REPORT'),('null',None,'ORDER_GATE_REPORT'),('missing',None,'ORDER_GATE_REPORT')]:
        data=copy.deepcopy(report); r=data['ultra_hp19_5m_pool']['M60_reproduction']
        if case=='missing':del r[key]
        else:r[key]=mutation
        cases.append({'field':key,'mutation':case,'stock':run(stock,data,old),'patched':run(patched,data,'ORDER_GATE_REPORT')})
for m in (stock,patched):run(m,report,'PASS')
flags=['-B']+['-O']*sys.flags.optimize
cli=[]
with tempfile.TemporaryDirectory() as td:
    p=Path(td)/'report.json'
    for key in [None,*want]:
        d=copy.deepcopy(report)
        if key is not None:d['ultra_hp19_5m_pool']['M60_reproduction'][key]=float(want[key])
        p.write_text(json.dumps(d))
        for name in ('stock_order_gate.py','exact_order_gate.py'):
            cmd=[sys.executable,*flags,str(root/name),'--reference',str(ref),'--period',str(stock.L_W105),'--p-limit',str(stock.MAX_LIMIT),'--report',str(p),'--report-mode','density']
            proc=subprocess.run(cmd,capture_output=True,text=True)
            j=json.loads(proc.stdout)
            expected=0 if key is None or name=='stock_order_gate.py' else 1
            if proc.returncode!=expected or (expected and j.get('code')!='ORDER_GATE_REPORT'):raise RuntimeError([cmd,expected,proc.returncode,j])
            cli.append({'field':key,'module':name,'exit':proc.returncode,'status':j['status'],'code':j.get('code')})
print(json.dumps({'contract_cases':cases,'cli_cases':cli,'status':'PASS'},sort_keys=True,indent=2))
