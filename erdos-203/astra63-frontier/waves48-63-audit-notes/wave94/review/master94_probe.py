#!/usr/bin/env python3
"""Adversarial W94 harness probes, local copies only."""
import importlib.util,json,os,shutil,subprocess,sys,tempfile,pathlib,math
src=pathlib.Path(sys.argv[1])
fixtures=pathlib.Path(sys.argv[2])
harness='test_w94_real_cert_regression.py'
spec=importlib.util.spec_from_file_location('m94',src/harness)
m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
def run(path, args):
    p=subprocess.run([sys.executable,'-B','-W','error::SyntaxWarning',str(path)]+args,capture_output=True,text=True)
    try: body=json.loads(p.stdout)
    except ValueError: body=p.stdout
    return {'rc':p.returncode,'body':body,'stderr':p.stderr}
report={}
with tempfile.TemporaryDirectory() as d:
    d=pathlib.Path(d)
    s=d/'src'
    shutil.copytree(src,s)
    f=d/'fake_fixtures'; f.mkdir()
    for nm in ('direction.json','fold.tsv','batch.tsv','join.json'):
        (f/nm).write_text('NOT A CERTIFICATE\n')
    # Live mode has no integrity audit; replacing child verifier with status-only
    # process makes four invalid files appear as valid live replay.
    p=s/'w94_real_cert_verifier.py'
    p.write_text("print('{\"status\":\"PASS\", \"errors\":[\"arithmetic skipped\"], \"periods_verified\":0, \"all_passed\":false}')\n")
    report['fake_live_child']=run(s/harness,['--verify-live-bundle',str(f)])
    # Selftest harness accepts a contradictory child object if only status/errors match.
    shutil.copy2(src/p.name,p)
    p=s/'w94_exp3_bbmst_2d_prototype.py'
    p.write_text("print('{\"status\":\"PASS\",\"all_passed\":false,\"checks\":{\"x\":false},\"actual_replay_run\":false,\"case_count\":0}')\n")
    report['selftest_stub']=run(s/harness,['--selftest'])
    # Real input + corrupted join (the live verifier only checks file exists).
    f2=d/'corrupt_join'; f2.mkdir()
    for nm in ('direction.json','fold.tsv','batch.tsv','join.json'):
        shutil.copy2(fixtures/nm,f2/nm)
    (f2/'join.json').write_text('not JSON; no joins verified\n')
    report['corrupt_join']=run(src/harness,['--verify-live-bundle',str(f2)])
    report['gate_no_fixture']=run(src/'w94_gate_peer_validator.py',['--selftest','--real-dir',str(d/'absent')])
    # strict_json loads nonfinite number produced by exponent overflow (not parse_constant).
    result=m.parse_strict_json('{"n":1e99999}')
    report['strict_json_exponent_overflow_accepted']=math.isinf(result['n'])
print(json.dumps(report,indent=2,sort_keys=True))
