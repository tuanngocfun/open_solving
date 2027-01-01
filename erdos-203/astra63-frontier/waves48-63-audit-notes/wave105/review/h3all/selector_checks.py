import subprocess, sys, json, pathlib, tempfile
SRC=pathlib.Path(__file__).resolve().parents[2]/'src'
SCRIPT=SRC/'w105_h3_all48_failclosed_v3.py'
cases=[
 ('empty',['--indices','']),
 ('whitespace',['--indices','  ']),
 ('zero',['--indices','0']),
 ('large',['--indices','49']),
 ('neg',['--indices','-1']),
 ('duplicate',['--indices','1,1']),
 ('bad_token',['--indices','abc']),
 ('empty_token',['--indices','1,']),
 ('reversed',['--range','8','7']),
 ('zero_start',['--range','0','48']),
 ('large_end',['--range','1','49']),
 ('conflicting',['--all','--indices','1']),
 ('conflicting_range',['--all','--range','1','48']),
]
checks=[]
for flag in ('-B','-BO'):
 for name,args in cases:
  r=subprocess.run([sys.executable,flag,str(SCRIPT),*args],capture_output=True,text=True)
  code='W105_H3_ERR_INVALID_SELECTION'
  payload=json.loads(r.stdout)
  ok=r.returncode==1 and payload['error_code']==code and payload['status']=='FAIL_CLOSED' and r.stderr.count(code)==1
  if not ok: raise RuntimeError((name,r.returncode,r.stdout,r.stderr))
  checks.append(dict(flag=flag,name=name,exit=r.returncode,payload=payload,stderr=r.stderr.strip()))
 print(flag, len(cases),'selector cases pass')
print(json.dumps(checks,indent=2))
