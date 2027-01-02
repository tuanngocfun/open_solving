import importlib.util
from pathlib import Path
from itertools import product
import json
import sys

def load(name,path):
    sp=importlib.util.spec_from_file_location(name,path)
    mod=importlib.util.module_from_spec(sp); sp.loader.exec_module(mod)
    return mod

def main():
    t=load('t05',Path(sys.argv[1])/'w78_t05_q17_q19_replacement_and_b1_b5.py')
    g=t.parse_historical(Path(sys.argv[2])/t.GEOM_LOG_REL)
    n=load('novel',Path(__file__).with_name('verify_novel.py'))
    out=[]
    for key,orb,fixed_lb in [((17,9,6,11,9,6),6,20),((19,10,8,11,9,8),6,22)]:
        S=n.reps(g[key],key[0])[orb-1]
        q,m,*_=key
        mvcs=t.enumerate_min_vc_bounded(q,m,S,fixed_lb-1)
        checked=0; result=None
        for K,C,D in mvcs:
            checked+=1
            r=t.exact(q,m,(S[0],S[1],C,D),())
            if r is not None:
                mp,T=r
                if not t.cov(T,mp,q*q):raise ValueError('coverage')
                result=dict(K=K,m_prime=mp,sets=T,drop_at_least=fixed_lb-K,pairs=len(T[0])*len(T[1]))
                break
        out.append(dict(key=key,orb=orb,checked=checked,total_mvc=len(mvcs),result=result))
    print(json.dumps(out))
if __name__=='__main__':main()
