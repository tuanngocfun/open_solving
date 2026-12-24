from pathlib import Path
import json, shutil, subprocess, tempfile, hashlib
src=Path('../../src/w45').resolve()
cases={
 'proper_common_divisor': lambda d: modline(d/'W45_S1_census_4m_5m/gcds_4m_5m_all.txt',lambda x:x.split()[0]+' 5'),
 'smaller_fake_upper': lambda d: modline(d/'W45_S1_census_4m_5m/ff_4m_5m_all.jsonl',lambda x: json.dumps(dict(json.loads(x),upper='1/100',deficit='99/100'))),
 'duplicate_matrix_cell': lambda d: mutate_mat(d/'W45_S6_g720_matrix/w45_s6_g720_matrix.json'),
 'empty_q29_results':lambda d:(d/'W45_S10_q29_pencil/w45_s10_q29_results.json').write_text('{}')
}
def modline(p,f):
 a=p.read_text().splitlines();a[0]=f(a[0]);p.write_text('\n'.join(a)+'\n')
def mutate_mat(p):
 a=json.loads(p.read_text());a['results'][-1]=a['results'][0];p.write_text(json.dumps(a))
for name,fn in cases.items():
 with tempfile.TemporaryDirectory() as tmp:
  d=Path(tmp)/'w45';shutil.copytree(src,d);fn(d)
  # Rehash the content in the mutated snapshot, keeping its file inventory.
  p=d/'SHA256SUMS.txt';out=[]
  for line in p.read_text().splitlines():
   _,f=line.split(maxsplit=1);out.append(hashlib.sha256((d/f).read_bytes()).hexdigest()+'  '+f)
  p.write_text('\n'.join(out)+'\n')
  proc=subprocess.run(['python3','-B','-O','run_all_verifiers.py'],cwd=d,text=True,capture_output=True,timeout=30)
  print(name,proc.returncode,proc.stdout.strip(),proc.stderr.strip(),flush=True)
