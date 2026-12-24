import sympy as s
m=s.Symbol('m')
def K(x,y,c,d):
    if x<0 or y<0 or c<0 or d<0 or x+y!=c+d: return 0
    return s.expand(sum(s.binomial(c,y-t)*s.binomial(d,t)*m**t for t in range(d+1) if 0<=y-t<=c))
H=K(4,4,4,4)
M=[]
for x in range(4):
 y=3-x
 M.append([K(x+5,y,4,4),K(x,y+5,4,4)])
M=s.Matrix(M)
from itertools import combinations
for i,j in combinations(range(4),2):
 D=s.factor(M[[i,j],:].det())
 R=s.resultant(D,H,m)
 print((i,j),'minor=',D,'resultant factors=',s.factorint(abs(int(R))))
