import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'lambda'))
import independent_tail as t
q=23; M=385; core=[47,139,277,829,1657,3313]
_,tr=t.wheel_total(q,M)
n,g,gen,gr,genr,rest,restr=t.head(q,M,core)
s=t.ceil(restr+tr-gr)
if s!=44629616321601498109725:raise RuntimeError('residual first moment drift')
print('q23 genuine/admissible and exact residual first moment ceiling',n,s)
