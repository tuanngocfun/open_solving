#!/usr/bin/env python3
"""Independent exact A3 quotient and A4 numerical certificate checker cross-checks."""
import argparse
import collections
import copy
import importlib.util
import json
from pathlib import Path


def require(c, msg):
    if not c:
        raise ValueError(msg)


def load(p, name):
    spec = importlib.util.spec_from_file_location(name, p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def canonical(q, m, shape):
    a, b, c, d = shape
    start = ((q-a, q-b, c, d), m % q)
    seen = {start}
    queue = [start]
    while queue:
        s, mm = queue.pop()
        for i in range(3):
            t = list(s)
            t[i], t[i+1] = t[i+1], t[i]
            mp = pow(mm, -1, q) if i != 1 else mm * pow(mm-1, -1, q)
            z = tuple(t), mp % q
            if z not in seen:
                seen.add(z)
                queue.append(z)
    return min(seen), len(seen)


def independent_covectors(cache_path):
    d = json.loads(cache_path.read_text())
    full = collections.defaultdict(list)
    residual = collections.defaultdict(list)
    for r, sh, q, m, tag, det in d['tested']:
        key = q, canonical(q, m, sh)[0]
        full[key].append((r, q, m, tag))
        if q >= 11 and 'W6_SURV' in tag:
            residual[key].append((r, q, m))
    h = collections.Counter(map(len, full.values()))
    require(len(full) == 431 and h == {1:362, 2:63, 3:1, 4:5}, 'quotient')
    require(len(residual) == 5 and sum(map(len,residual.values())) == 10, 'residual')
    print('BFS adjacent S4 generators: 431 classes; histogram', dict(sorted(h.items())))
    print('Historical W6_SURV groups', list(residual.values()))


def witness_checks():
    total = 0
    for q in range(5,102,2):
        s = (q-1)//2
        m = (q+1)//2
        for t in range(1,s):
            A = {sg*x % q for sg in (1,-1) for x in range(1,s-t+2)}
            B = {y % q for y in range(-t,t+1)}
            C = {z % q for z in range(1-t,t)} | {s,q-s}
            D = {sg*x % q for sg in (1,-1) for x in range(t//2+1,s-(t+1)//2+1)}
            F = [set(range(q))-A, set(range(q))-B, C, D]
            def hits(x,y,sets):
                v = (x % q,y % q,(x+y)%q,(x+m*y)%q)
                return tuple(i for i in range(4) if v[i] in sets[i])
            require(hits(0,0,F)==(0,2), 'origin primal')
            require(hits(0,t,F)==(0,) and hits(1,-1,F)==(2,), 'private primal')
            dual = [F[2],{-v % q for v in F[1]},F[0],F[3]]
            require(hits(0,0,dual)==(0,2), 'origin dual')
            require(hits(t,-t,dual)==(2,) and hits(0,1,dual)==(0,), 'private dual')
            total += 1
    require(total == 1225,'count')
    print('Direct origin/private witness checks primal and dual:',total,'each')


def main():
    p = argparse.ArgumentParser()
    for n in ('cache','w69-primality','strict-ecpp','strict-pock','pock-json','ecpp-json'):
        p.add_argument('--'+n,required=True,type=Path)
    args=p.parse_args()
    independent_covectors(args.cache)
    witness_checks()
    w69=load(args.w69_primality,'w69')
    es=load(args.strict_ecpp,'strict_ecpp')
    ps=load(args.strict_pock,'strict_pock')
    P,Q=(0,1),(0,6)
    # An actual mixed CRT addition is not an affine result modulo both factors.
    R=w69.ec_add(P,Q,1,35)
    require(R==(9,12) and es.ec_add_strict(P,(0,6),1,7) is None,'mixed CRT reproduction')
    try:
        es.ec_add_strict(P,Q,1,35)
    except ValueError:
        print('W69 mixed CRT accepted',R,'but strict W67 rejects')
    else:
        raise ValueError('strict verifier failed to reject')
    cert=json.loads(args.pock_json.read_text())
    checked=set()
    moduli=sorted({x[2] for x in json.loads(args.cache.read_text())['tested']})
    ecpp=json.loads(args.ecpp_json.read_text())
    base=[n for n in moduli if n < 2**64]
    targets=[n for n in moduli if n>=2**64 and n!=int(ecpp['prime_decimal'])]
    require(len(base)==137 and all(ps.deterministic_mr64(n) for n in base),'MR64')
    for n in targets:
        ps.check_certificate(n,cert['certificates'],checked)
    require(len(targets)==17 and len(checked)==97,'Pocklington')
    r=es.verify_ecpp_cert(ecpp)
    require(r['links']==23 and r['terminal']==2270707041304381,'ECPP')
    print('Genuine exact target set:',len(base),len(targets),r['links'],'ECPP links; strict cert checks PASS')
    mutant=copy.deepcopy(cert['certificates'])
    n=cert['proved'][0]
    mutant[str(n)]['factors'].append(mutant[str(n)]['factors'][0])
    w69.verify_pocklington_recursive(n,mutant,set())
    try:
        ps.check_certificate(n,mutant,set())
    except ValueError:
        print('W69 accepts duplicate Pocklington factor for',n,'strict W65 rejects')
    else:
        raise ValueError('strict Pocklington verifier accepted duplicate')

if __name__=='__main__':
    main()
