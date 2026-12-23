#!/usr/bin/env python3
"""Independent equivalent threat-model tests, not drop-in rerun of old AST API."""
import copy
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from pinned_gate_v4 import *

results=[]
def check(name,fn,accepted=False):
    try:
        fn()
        actual=True; detail="accepted"
    except (Reject,ValueError,TypeError,OSError,KeyError) as e:
        actual=False; detail=str(e)
    if actual != accepted:
        raise RuntimeError(f"{name}: expected acceptance {accepted}, got {actual}: {detail}")
    results.append((name, "PASS", "accepted" if accepted else "rejected"))

def row(q=11,moment="w_p",family="w_p",old=100,new=80):
    return {"q":q,"kernel_type":"row_support_B0B1","prior_cap_model":"model_b_restored",
            "moment_weight_type":moment,"family_label":family,"dmax_declared":5000,
            "dmax_used":5000,"old_S":str(old),"new_S":str(new),"delta_S":str(new-old),
            "status":"PASS" if new<old else "NO-GO"}

def doc(rows=None,moment="w_p",family="w_p"):
    rows=rows if rows is not None else [row(11,moment,family),row(13,moment,family,100,110)]
    ds=[int(r["delta_S"]) for r in rows]
    return {"schema_version":2,"scale_S":str(S),"moment_weight_type":moment,"family_label":family,
            "rows":rows,"summary":{"sum_delta_S":str(sum(ds)), "pass_only_sum_delta_S":str(sum(d for d in ds if d<0)),
            "pass_count":sum(d<0 for d in ds),"row_count":len(ds)}}

def contract(d,name="result.json"):
    return {"path":name,"moment_weight_type":d["moment_weight_type"],"family_label":d["family_label"],
            "dmax":5000,"rows":copy.deepcopy(d["rows"])}

def write_manifest(root):
    files=sorted(p for p in root.rglob("*") if p.is_file() and p.name!=MANIFEST)
    raw="".join(f"{digest(p.read_bytes())}  {str(p.relative_to(root))}\n" for p in files).encode()
    (root/MANIFEST).write_bytes(raw)
    return digest(raw),[str(p.relative_to(root)) for p in files]

def write_policy(path,root,docs):
    pin,names=write_manifest(root)
    p={"manifest_sha256":pin,"inventory":names,"results":[contract(d,n) for n,d in docs.items()]}
    raw=json.dumps(p).encode();path.write_bytes(raw);return digest(raw)

def put_doc(path,d): path.write_text(json.dumps(d),encoding="utf8")

def main():
  with tempfile.TemporaryDirectory() as tmp:
    tmp=Path(tmp); root=tmp/"bundle"; root.mkdir(); p=tmp/"external_policy.json"
    source=b"from pathlib import Path\nSCALE_S=10**24\nDMAX=5000\ndef compute_stage(old,new):\n return new-old\nroot=Path('.')/'file'\n"
    (root/"producer.py").write_bytes(source)
    d=doc();put_doc(root/"result.json",d)
    policy_pin=write_policy(p,root,{"result.json":d})
    base_pin=digest((root/MANIFEST).read_bytes())
    check("CONTROL: approved snapshot+Path / producer",lambda:verify_results(root,p,policy_pin),True)

    def producer_mutation(source_new):
        case=tmp / ("producer_case_"+str(len(results)))
        shutil.copytree(root,case)
        (case/"producer.py").write_bytes(source_new)
        write_manifest(case) # attacker rehashes bundle; outside pin is unchanged
        verify_results(case,p,policy_pin)
    def semantic_change(fn):
        x=copy.deepcopy(d);fn(x);validate(x,contract(d))
    def invalid_doc(x):
        validate(x,contract(x)) # must fail even if bad fixture's row data supplied by trusted policy
    def mutated_doc(fn):
        x=copy.deepcopy(d);fn(x);put_doc(tmp/"mutated.json",x);invalid_doc(x)
    def mark_cli():
        case=tmp/"poison";case.mkdir()
        poison=copy.deepcopy(d);poison["schema_version"]=999
        put_doc(case/"poison.json",poison)
        pol=tmp/"poison_policy.json"
        pin=write_policy(pol,case,{"poison.json":poison})
        r=subprocess.run([sys.executable,"-BO",str(Path(__file__).with_name("pinned_gate_v4.py")),
                          "results",str(case),str(pol),pin],capture_output=True,text=True)
        # The gate must run and reject actual bad schema, not fail to start.
        if r.returncode != 1 or "REJECT: schema/scale mismatch" not in r.stderr:
            raise RuntimeError(f"wrong CLI rejection: {r.returncode}: {r.stderr}")
        raise Reject("poison CLI correctly rejected")
    def compensation():
        x=doc([row(11,old=100,new=75),row(13,old=100,new=115)])
        validate(x,contract(d))
    def dupcross():
        case=tmp/"cross";case.mkdir()
        a=doc([row(11)]);b=doc([row(11,new=70)])
        put_doc(case/"a.json",a);put_doc(case/"b.json",b)
        pol=tmp/"cross_policy.json"
        pin=write_policy(pol,case,{"a.json":a,"b.json":b})
        verify_results(case,pol,pin)
    def symlink():
        case=tmp/"symlink";shutil.copytree(root,case)
        (case/"linked_dir").symlink_to(tmp,target_is_directory=True)
        verify_results(case,p,policy_pin)

    # W29 equivalent 28 attacks.
    check("01 json_dup_key_nested_array_object",lambda:strict_json(b'{"a":[{"x":1,"y":[{"k":2,"k":3}]}]}'))
    check("02 json_dup_key_unicode_escape",lambda:strict_json(b'{"q":11,"\\u0071":11}'))
    check("03 json_sci_notation_float_1e24",lambda:strict_json(b'{"scale_S":1e24}'))
    check("04 json_negative_zero_float",lambda:strict_json(b'{"delta_S":-0.0}'))
    for i,name,v in [(5,"unicode_digit","١١"),(6,"fullwidth_digit","１１"),(7,"negative_zero","-0"),(8,"leading_zero","011"),(9,"trailing_newline","11\n")]:
        check(str(i)+" json_"+name,lambda v=v:integer(v))
    check("10 json_unvalidated_extra_field",lambda:semantic_change(lambda x:x.update(extra_bound="1e24",schema_version=999)))
    attacks=[("exec",b"def f(): return exec('1')\n"),("eval",b"def f(): return eval('1')\n"),
       ("dunder_import",b"def f(): return __import__('os')\n"),("getattr",b"import builtins\ndef f(): return getattr(builtins,'eval')('1')\n"),
       ("if_true_raise",b"if True: raise RuntimeError('stub')\n"),("function_raise",b"def f(): raise RuntimeError('stub')\n"),
       ("float_constructor",b"def f(): return float('0.5')\n"),("true_division",b"def f(): return 1/2\n"),
       ("dmax_mismatch",source+b"\nDMAX=2000\n"),("scale_mismatch",source.replace(b"10**24",b"10**23"))]
    for i,(name,src) in enumerate(attacks,11):
        check(f"{i} producer_{name}_rehash",lambda src=src:producer_mutation(src))
    check("21 json_scale_wrong",lambda:mutated_doc(lambda x:x.update(scale_S=str(10**23))))
    check("22 missing_pass_sum",lambda:mutated_doc(lambda x:x["summary"].pop("pass_only_sum_delta_S")))
    check("23 top_moment_missing",lambda:semantic_change(lambda x:x.pop("moment_weight_type")))
    check("24 family_mismatch",lambda:mutated_doc(lambda x:x.update(family_label="raw_occupancy")))
    check("25 composite_q",lambda:invalid_doc(doc([row(15)])))
    check("26 summary_bad_counts",lambda:mutated_doc(lambda x:x["summary"].update(pass_count=999,row_count=999)))
    check("27 cli_semantics",mark_cli)
    check("28 compensation_delta",compensation)
    # W30 equivalent 12 attacks.
    new_logic=[("negative_pow",b"def f(): return 10**-1\n"),
      ("obfuscated_eval",b"import builtins\ndef f(): return builtins.__dict__[bytes([101,118,97,108]).decode()]('1')\n"),
      ("if_not_false_raise",b"if not False: raise RuntimeError('stub')\n"),
      ("disguised_scale",source.replace(b"10**24",b"1000*10**20")),
      ("dmax_default",source+b"\ndef run(dmax=2000): return dmax\n")]
    for i,(name,src) in enumerate(new_logic,29):
        check(f"{i} producer_{name}_rehash",lambda src=src:producer_mutation(src))
    check("34 duplicate_q_cross_file",dupcross)
    check("35 q_1_and_4",lambda:invalid_doc(doc([row(1),row(4)])))
    check("36 pass_sum_tampered",lambda:mutated_doc(lambda x:x["summary"].update(pass_only_sum_delta_S="-999")))
    check("37 symlink_dir",symlink)
    check("38 BOM_whitespace_keys",lambda:strict_json(b'{"q":11,"\\ufeffq":99,"q\\u00a0":100,"scale_S ":"1000"}'))
    check("39 producer_int_truediv_rehash",lambda:producer_mutation(b"def f(): return int.__truediv__(1,2)\n"))
    check("40 manifest_trailing_space_CRLF",lambda:manifest_entries((f"{'a'*64}  producer.py \r\n").encode()))

    # additional fixtures
    check("41 negative_zero_JSON_integer",lambda:strict_json(b'{"q":-0}'))
    check("42 JSON_boolean_integer",lambda:integer(True))
    check("43 nonfinite",lambda:strict_json(b'{"q":NaN}'))
    check("44 path_traversal",lambda:manifest_entries((f"{'a'*64}  ../producer.py\n").encode()))
    check("45 duplicate_manifest_line",lambda:manifest_entries((f"{'a'*64}  producer.py\n"*2).encode()))
    check("46 manifest_absolute",lambda:manifest_entries((f"{'a'*64}  /producer.py\n").encode()))
    check("47 disguised_status",lambda:mutated_doc(lambda x:x["rows"][0].update(status="NO-GO")))
    check("48 dmax_used_mismatch",lambda:mutated_doc(lambda x:x["rows"][0].update(dmax_used=4999)))
    check("49 forbidden_DP1",lambda:mutated_doc(lambda x:x["rows"][0].update(prior_cap_model="dp1_unproved")))
    check("50 forbidden_h57",lambda:mutated_doc(lambda x:x["rows"][0].update(kernel_type="h57_gcd_flawed")))
    def added():
        case=tmp/"added";shutil.copytree(root,case);(case/"unlisted").write_text("x")
        snapshot(case,base_pin)
    check("51 unlisted_file",added)
    def missing():
        case=tmp/"missing";shutil.copytree(root,case);(case/"producer.py").unlink()
        snapshot(case,base_pin)
    check("52 missing_file",missing)
    def emptydir():
        case=tmp/"emptydir";shutil.copytree(root,case);(case/"empty").mkdir()
        snapshot(case,base_pin)
    check("53 extra_empty_dir",emptydir)
    def hardlink():
        case=tmp/"hardlink";shutil.copytree(root,case); (case/"producer.py").unlink()
        os.link(root/"producer.py",case/"producer.py")
        snapshot(case,base_pin)
    check("54 hardlink",hardlink)
    check("55 policy_pin_wrong",lambda:verify_results(root,p,"0"*64))
    print("\n".join(" | ".join(r) for r in results))
    
    # Wave 31-32 V3 adversarial probes: symlinked parent of root + uppercase .JSON smuggling
    sym_parent = tmp / "sym_parent"
    real_parent = tmp / "real_parent"
    real_parent.mkdir()
    shutil.copytree(root, real_parent / "bundle")
    sym_parent.symlink_to(real_parent)
    check("V3_ADVERSARIAL: symlinked parent of root rejected", lambda: verify_results(sym_parent / "bundle", p, policy_pin), False)

    case_upper = tmp / "case_upper_json"
    shutil.copytree(root, case_upper)
    (case_upper / "UNLISTED.JSON").write_text("{}", encoding="utf8")
    p_upper = tmp / "policy_upper.json"
    pin_upper = write_policy(p_upper, case_upper, {"result.json": d})
    check("V3_ADVERSARIAL: uppercase .JSON unlisted file rejected", lambda: verify_results(case_upper, p_upper, pin_upper), False)

  print(f"TOTAL: {len(results)} checks: 1 positive + {len(results)-1} negative")
if __name__=="__main__":main()
