import json, math
from fractions import Fraction
p=31;e=30;m=60
if not (pow(2,e,p)==pow(3,e,p)==1 and all((pow(2,e//q,p),pow(3,e//q,p))!=(1,1) for q in [2,3,5])):
    raise ValueError('order')
cases=[pow(2,m*a,p)*pow(3,m*b,p)%p for a in range(31) for b in range(31)]
actual=Fraction(cases.count(1),len(cases))
predicted=Fraction(1,e)
if actual!=1 or predicted!=Fraction(1,30):raise ValueError('countermodel')
print(json.dumps({'p':p,'joint_order':e,'M':m,'center_cell':[0,0],'class':1,'actual_conditional_mass':str(actual),'unguarded_formula_mass':str(predicted),'strict_countermodel':actual>predicted}))
