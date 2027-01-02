"""Strict-membership linear constraints around the integer AP lift; test slope digit=1."""
from itertools import product
import json
def consistent(rows,n,q):
 M=[[x%q for x in row] for row in rows];r=0
 for j in range(n):
  p=next((i for i in range(r,len(M)) if M[i][j]),None)
  if p is None:continue
  M[r],M[p]=M[p],M[r];v=pow(M[r][j],-1,q)
  M[r]=[x*v%q for x in M[r]]
  for i in range(r+1,len(M)):
   a=M[i][j]
   if a:M[i]=[(x-a*y)%q for x,y in zip(M[i],M[r])]
  r+=1
 return not any(not any(row[:-1]) and row[-1] for row in M),r
records=[]
for k in range(1,5):
 A=B=tuple(range(-5,6)); C=tuple(range(-(9-k),10-k));D=tuple(range(-k,k+1))
 cols={(j,z):i for i,(j,z) in enumerate((j,z) for j,S in enumerate((A,B,C,D)) for z in S)}
 n=len(cols)
 rows=[]
 for a,b in product(A,B):
  c=a+b;d=a-b
  if c in C and d in D:continue
  row=[0]*(n+1);row[cols[(0,a)]]=1
  if c in C: row[cols[(1,b)]]=1;row[cols[(2,c)]]=-1
  elif d in D: row[cols[(1,b)]]=-1;row[cols[(3,d)]]=-1;row[-1]=-b
  else:raise ValueError('invalid integer cover')
  rows.append(row)
 for q in (19,23,29,31,37,101):
  ok,rank=consistent(rows,n,q)
  records.append({'k':k,'q':q,'strict_slope_digit_1_consistent':ok,'rank':rank,'vars':n})
print(json.dumps(records))
