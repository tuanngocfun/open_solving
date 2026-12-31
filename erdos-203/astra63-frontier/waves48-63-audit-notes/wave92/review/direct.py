"""Independent Batch 1A full-power replay. Requires gmpy2 and W91 cohort.json."""
import json
import sys
from pathlib import Path
from multiprocessing import Pool
from gmpy2 import gcd, mpz

EXPECTED = [10701600,10920000,10299960,10225800,10322400,10474200,10867500,10909800]

def largest(n):
    d = 2
    while d*d <= n:
        if n % d:
            d += 1
        else:
            n //= d
    return n

def select(ids):
    if len(ids)!=61 or any(type(i)!=int or not 1<i<11000001 for i in ids) or len(set(ids))!=61:
        raise ValueError("bad cohort")
    first = sorted(ids, key=lambda i:(largest(i),i))[:8]
    if first != EXPECTED:
        raise ValueError("unexpected canaries")
    return first

def compute(n):
    g = gcd(mpz(2)**n-1,mpz(3)**n-1)
    print(n, g.bit_length(), flush=True)
    return f"{n}\t{g:x}\n"

def compare(actual, fresh):
    if actual != fresh:
        raise ValueError("ID/G ledger mismatch")

def reject(fun,*args):
    try:
        fun(*args)
    except ValueError:
        return
    raise RuntimeError("mutation escaped")

if __name__ == "__main__":
    cohort = json.loads(Path(sys.argv[1]).read_text())
    ids = cohort["other61"]
    if set(ids).intersection(cohort["prior22"]):
        raise ValueError("cohort overlap")
    selected = select(ids)
    reject(select, [2 if n==selected[0] else n for n in ids])
    reject(select, ids[:-1]+ids[:1])
    with Pool(2) as pool:
        rows = pool.map(compute, sorted(selected))
    fresh = ''.join(rows).encode('ascii')
    for i,row in enumerate(rows):
        n,g = row.split()
        for bad in [f"{int(n)+1}\t{g}",f"{n}\t{int(g,16)+1:x}\n"]:
            reject(compare, ''.join(rows[:i]+[bad]+rows[i+1:]).encode('ascii'), fresh)
    print("18 mutations rejected",flush=True)
    for name in ("fold.tsv","batch.tsv"):
        compare(Path(__file__).with_name(name).read_bytes(),fresh)
        print(name,"8/8",flush=True)
