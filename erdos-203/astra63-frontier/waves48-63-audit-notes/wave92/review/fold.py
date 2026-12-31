import gmpy2 as g
IDS=(10701600,10920000,10299960,10225800,10322400,10474200,10867500,10909800)
from pathlib import Path
from multiprocessing import Pool
base=Path(__file__).resolve().parent
def fold(L):
    M=(g.mpz(1)<<L)-1
    r=g.mpz(1)
    for digit in bin(L)[2:]:
        r=r*r*(3 if digit=='1' else 1)
        while r>M:
            r=(r&M)+(r>>L)
    return f'{L}\t{g.gcd(M,r-1):x}\n'
if __name__=='__main__':
    ids=sorted(IDS)
    if len(set(ids))!=8 or len(ids)!=8: raise ValueError('cohort')
    with Pool(3) as p, (base/'fold.tsv').open('w') as f:
        for line in p.imap(fold,ids):
            f.write(line); f.flush()
