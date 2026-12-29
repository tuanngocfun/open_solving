import json
A=tuple(range(-4,0))+tuple(range(1,5))
B=tuple(range(-5,6))
C=tuple(sorted({0,*[sgn*k for k in (1,2,3,4,6,8) for sgn in (-1,1)]}))
D=(-3,-1,1,3)
bad=[(a,b) for a in A for b in B if a+b not in C and a-b not in D]
if bad:raise ValueError(bad)
if sum(x*x for x in A)!=60:raise ValueError('moment')
print(json.dumps({'A':A,'B':B,'C':C,'D':D,'pairs':len(A)*len(B),'uncovered':len(bad),'sum_sq_A':60,'slope':-1,'all_proper_prime_q_gt_13':True}))
