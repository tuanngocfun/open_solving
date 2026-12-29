from math import comb
n=0
for a in range(2,25):
 for b in range(2,25):
  for d in range(1,a+b-2):
   c=a+b-2-d
   def co(j):
    i=b-1-j
    return comb(c,i)*comb(d,j) if 0<=i<=c and 0<=j<=d else 0
   for j in range(d+1):
    if (j+1)*(c-b+j+2)*co(j+1)!=(d-j)*(b-1-j)*co(j):
     raise RuntimeError((a,b,c,d,j))
    n+=1
print(n,'coefficient recurrences certified')
