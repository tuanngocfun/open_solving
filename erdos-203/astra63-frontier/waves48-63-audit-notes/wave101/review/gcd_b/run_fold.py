import json, pathlib, subprocess, sys, time
BASE=pathlib.Path(__file__).resolve().parent
src=pathlib.Path(sys.argv[1]) if len(sys.argv)>1 else BASE.parent.parent / "input/w101_ge100_open397_certificates.json"
rows=json.loads(src.read_text())["certificates"][100:200]
if len(rows)!=100: raise ValueError('Incorrect row count')
with open(BASE/'input.txt','w') as f:
 for row in rows:
  p=1
  for prime,v in row["factors"]:
   if type(prime) is not int or type(v) is not int or prime<2 or v<1: raise ValueError('invalid factor')
   p*=prime**v
  f.write(f"{row['L']} {p}\n")
subprocess.run(["g++","-O3","-std=c++17","-Wall","-Wextra","-Werror",str(BASE/'exact_fold.cpp'),"-lgmp","-o",str(BASE/'exact_fold')],check=True)
t=time.monotonic()
with open(BASE/'input.txt','r') as i,open(BASE/'rows.jsonl','w') as o:
 rc=subprocess.run([str(BASE/'exact_fold')],stdin=i,stdout=o)
res=[json.loads(x) for x in (BASE/'rows.jsonl').read_text().splitlines()]
summary={'start_index':100,'end_index':199,'method':'GMP exact Mersenne folding and integer equality','elapsed_s':time.monotonic()-t,'exit':rc.returncode,'count':len(res),'matches':sum(r['matches'] for r in res),'rows':res}
(BASE/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print({k:v for k,v in summary.items() if k!='rows'})
if rc.returncode!=0 or len(res)!=100 or any(not r['matches'] for r in res): raise SystemExit(1)
