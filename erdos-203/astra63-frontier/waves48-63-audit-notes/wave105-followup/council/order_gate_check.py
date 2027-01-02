#!/usr/bin/env python3
"""Independent bounded-order census and contract review; no writes to W105."""
import importlib.util
import json
import math
import pathlib
import sys
import tempfile

root = pathlib.Path(__file__).resolve().parent.parent
spec = importlib.util.spec_from_file_location("og", root / "order_gate/exact_order_gate.py")
g = importlib.util.module_from_spec(spec)
spec.loader.exec_module(g)

def require(c, msg):
    if not c:
        raise RuntimeError(msg)

def direct_rows(L, Q):
    out = []
    for p in range(5, Q + 1):
        if any(p % n == 0 for n in range(2, math.isqrt(p) + 1)):
            continue
        def order(b):
            a = b % p
            d = 1
            while a != 1:
                a = a * b % p
                d += 1
            return d
        a, b = order(2), order(3)
        e = math.lcm(a,b)
        if L%e == 0:
            out.append((p,a,b,e))
    return out

checks = 0
for L in list(range(1,101)) + [240,300,504,720,840,1260]:
    for Q in (2,3,4,5,17,31,47,101,173):
        require(g.census(L,Q)[0] == direct_rows(L,Q), (L,Q))
        checks += 1

ref = g.canonical_bytes(direct_rows(12,47))
header = g.HEADER.encode()
negative = {
    'missing_header': b'',
    'crlf': ref.replace(b'\n',b'\r\n'),
    'nonnumeric': ref + b'17\t7\t2\tNaN\n',
    'blank': ref + b'\n',
    'nul': ref + b'\x00\n',
    'unicode_digit': ref + '٥\t4\t4\t4\n'.encode(),
    'leadingzero': ref.replace(b'5\t4',b'05\t4',1),
    'whitespace': ref + b'19\t 1\t1\t1\n',
    'nonminimal': ref.replace(b'5\t4\t4\t4',b'5\t12\t12\t12',1),
    'omitted': b'\n'.join(ref.split(b'\n')[:-2])+b'\n',
    'duplicate': ref + ref.split(b'\n')[1]+b'\n',
    'overscope': ref + b'999983\t1\t1\t1\n',
    'composite': ref + b'15\t1\t1\t1\n',
}
neg_result={}
with tempfile.TemporaryDirectory() as d:
    p=pathlib.Path(d)/'reference.tsv'
    for tag, raw in negative.items():
        p.write_bytes(raw)
        try:
            g.verify_reference(p,12,47)
        except g.GateError as exc:
            neg_result[tag]=exc.code
        else:
            raise RuntimeError('accepted '+tag)
    p.write_bytes(ref)
    r,_=g.verify_reference(p,12,47)
    require(r['complete_finite_scope'] and not r['unrestricted_scope'], 'scope')
# Edge cases: strict report counters are type checked only for population;
# equal floats on numeric expected metadata fields pass and must never be proof.
density={"ultra_hp19_5m_pool":{"L":g.L_W105,"reproduction_exact_match":True,"M60_reproduction":{
    "population":2190,"M":60.0,"groups":308.0,"center_states":5005.0,"worst_U_size":1700.0,
    "bound":"3761064367820154163/3337904208038400000","strict_excluded":False}}}
report = g.report_contract(density,'density',2190)
require(report['report_computation_independently_verified_by_this_gate'] is False, 'false downstream proof')
# Reject duplicates, non-standard constants and nonboolean flags
for bad in (b'{"x":1,"x":2}',b'{"x":NaN}',b'{"x":Infinity}'):
    try: g.parse_json_strict(bad)
    except g.GateError: pass
    else: raise RuntimeError('bad JSON')
density['ultra_hp19_5m_pool']['reproduction_exact_match']=1
try: g.report_contract(density,'density',2190)
except g.GateError: pass
else: raise RuntimeError('boolean coerced')
print(json.dumps({"independent_direct_cases": checks,"negative_cases":neg_result,
      "metadata_float_fields_accepted":True,"metadata_only":report}, sort_keys=True, indent=2))
