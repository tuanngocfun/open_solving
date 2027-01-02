"""Check reciprocal-tail corrections independently via direct finite series products."""
q=101
checks=0
for a in range(3,12):
 for e3 in (0,1,3,17):
  for e4 in (0,1,7):
   for e6 in (0,1,5):
    p=[1]+[0]*a
    p[3]=(-e3)%q
    if a>=4:p[4]=(-e4)%q
    if a>=6:p[6]=(-e6)%q
    h=[1]
    for n in range(1,10):
      h.append(-sum(p[k]*h[n-k] for k in range(1,min(n,a)+1))%q)
    if a<6 and h[6]!=e3**2%q:raise ValueError("h6")
    if a<8 and h[8]!=h[4]**2%q:raise ValueError("h8")
    if a<9 and e4==0 and h[9]!=(2*h[3]*h[6]-h[3]**3)%q:raise ValueError("h9")
    checks+=1
print(f"{checks} finite-field parameter tuples: reciprocal corrections PASS")
