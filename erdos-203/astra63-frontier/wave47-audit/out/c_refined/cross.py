from pathlib import Path
from collections import Counter
p=Path(__file__).resolve().parent
def read(f):
 out={}
 for line in f.read_text().splitlines()[1:]:
  L,a,b=map(int,line.split())
  if L in out:raise ValueError('duplicate')
  out[L]=(a,b)
 return out
base=read(p.parent/'exact_stageA/unclosed.tsv')
old=read(p.parent/'d_refinedap/new_exclusions.tsv')
pending=read(p.parent/'d_refinedap/unclosed.tsv')
if set(old)&set(pending) or set(base)!=set(old)|set(pending):raise ValueError('partition')
for label,rows in [('excluded',old),('pending',pending)]:
 for L,(a,b) in rows.items():
  if not 1<=L<=7000000 or a!=base[L][1] or a<10**12 or b>a or (b<10**12)!=(label=='excluded'):raise ValueError((L,a,b))
print('complete old-unresolved partition',len(base),len(pending),len(old))
print('new exclusion by million',sorted(Counter((L-1)//1000000+1 for L in old).items()))
print('closest to threshold',max(old.items(),key=lambda kv:kv[1][1]))
