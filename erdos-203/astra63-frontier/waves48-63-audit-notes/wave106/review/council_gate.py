import sys,json,subprocess,tempfile
from pathlib import Path
from math import gcd
G=Path(__file__).parent/'gate'
S=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'repo/erdos-203/astra63-frontier/waves48-63-audit-notes/wave105/source'
ref=S/'w103_ultra_hp19_pool_5m.tsv'
# Construct minimal metadata without accessing original density output, explicitly NOT proof.
fields={"M":60,"groups":308,"center_states":5005,"worst_U_size":1700,"population":2190,"bound":"3761064367820154163/3337904208038400000","strict_excluded":False}
record={"ultra_hp19_5m_pool":{"L":1057002999212160000,"reproduction_exact_match":True,"M60_reproduction":fields}}
assertion=[]
def run(name,script,raw,expect):
    f.write_text(raw)
    cmd=[sys.executable,'-B']+(['-O'] if sys.flags.optimize else [])+[str(G/script),'--reference',str(ref),'--period','1057002999212160000','--p-limit','5000000','--report',str(f),'--report-mode','density']
    p=subprocess.run(cmd,capture_output=True,text=True)
    j=json.loads(p.stdout)
    if p.returncode!=expect or (expect==0 and j["receipt"]["report_contract"]["report_computation_independently_verified_by_this_gate"] is not False):
        raise RuntimeError((name,p.returncode,j))
    assertion.append({"name":name,"exit":p.returncode,"status":j["status"],"code":j.get("code")})
with tempfile.TemporaryDirectory() as d:
    f=Path(d)/'t.json'
    raw=json.dumps(record)
    run('hand-constructed metadata only','exact_order_gate.py',raw,0)
    for script,expect in [('stock_order_gate.py',0),('exact_order_gate.py',1)]:
        mutant=raw.replace('"M": 60','"M": 6e1')
        run('exponent-form float '+script,script,mutant,expect)
    run('duplicate key','exact_order_gate.py',raw.replace('"groups": 308','"groups": 308, "groups": 308'),1)
    run('NaN','exact_order_gate.py',raw.replace('"M": 60','"M": NaN'),1)
    run('wrong nested type','exact_order_gate.py',raw.replace(json.dumps(fields),'[]'),1)
    run('equivalent noncanonical rational','exact_order_gate.py',raw.replace('3761064367820154163/3337904208038400000','7522128735640308326/6675808416076800000'),1)
print(json.dumps(assertion,sort_keys=True,indent=2))
