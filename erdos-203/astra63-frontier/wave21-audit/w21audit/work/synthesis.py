"""Exact compatible budget replacements, no full DFT regeneration."""
from fractions import Fraction as F
from math import ceil
S=10**24
a=2839098056212535176474457
oldhead=563918123605296027201127
head=ceil(F(487510572404618631002368736981,987228088994700000000000000000)*S)
strat=48077122359533832837823
directional=796290442098975676946436-778946033631793584729997
b=2787779222911843374799054
oldtail=99984806355000000000000
newtail=98498370867160318527441
assertions={
'W20A_new_head': (a-oldhead+head,2768997499022973359713095),
'Model_A_strat_direction_head': (a-oldhead+head-strat-directional,2703575968196257434658833),
'Model_B_head_suffix':(b-oldhead+head-oldtail+newtail,2716192230234441876565133)}
for name,(v,expected) in assertions.items():
 if v!=expected:raise RuntimeError(name)
 print(name,v,'/',S,'ceil6',ceil(F(v*10**6,S))/10**6)
