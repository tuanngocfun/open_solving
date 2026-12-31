"""Independent mathematical replay for W100 bounded CEGAR prefixes.
Use: PYTHONPATH=<incoming>:<ortools-dir> python -B cegar_independent.py run <output>
or python -B cegar_independent.py replay <output>.
The raw capture is taken via the stock arithmetic verifier callback;
the offline checker recomputes CRT, all coverage, cursor, chain and terminal size.
"""
import sys, json, math, hashlib, time
from pathlib import Path

def need(test, message):
    if not test:
        raise ValueError(message)

def sha(o):
    return hashlib.sha256(json.dumps(o, sort_keys=True, separators=(',', ':'), ensure_ascii=True).encode()).hexdigest()

def trial_prime(p):
    return p > 1 and all(p % d for d in range(2, math.isqrt(p)+1))

def hit(a, b, m, ps):
    return any((m*pow(2,a,p)*pow(3,b,p)+1)%p==0 for p in ps)

def dimensions(pts, ps):
    # Independent cardinality derivation for commander4.
    def amo(k):
        if k<=4:
            return 0,k*(k-1)//2
        sizes=[min(4,k-i) for i in range(0,k,4)]
        av=sum(g>1 for g in sizes)
        cl=sum(g*(g-1)//2 + (g if g>1 else 0) for g in sizes)
        av2,cl2=amo(len(sizes))
        return av+av2,cl+cl2
    v,c=0,len(pts)
    for p in ps:
        k=len({(-pow(pow(2,a,p)*pow(3,b,p),-1,p))%p for a,b in pts})
        av,cl=amo(k)
        v+=k+av
        c+=cl
    return {'num_vars':v,'num_clauses':c}

def replay(packet):
    period, ar, run, logs = (packet[k] for k in ('period','arithmetic','receipt','raw_witnesses'))
    records=ar['prime_records']
    ps=[r['p'] for r in records]
    need(ps==sorted(set(ps)) and all(trial_prime(p) for p in ps),'prime pool')
    G=math.gcd((1<<period)-1,pow(3,period)-1)
    need(math.prod(p**r['valuation'] for p,r in zip(ps,records))==G,'complete prime factorization')
    need(ar['table_sha256']==sha(records),'arithmetic table digest')
    gen={'schema_version':'w99.cegar.receipt.v1','kind':'genesis','period':period,
         'prime_count':len(ps),'arithmetic_table_sha256':ar['table_sha256'],
         'seed_int':2026099,'seed_size':12}
    prev=sha(gen)
    need(prev==run['genesis_receipt_sha256'],'genesis digest')
    points=[(i//4,i%4) for i in range(12)]
    cursor=12
    covered=0
    need(len(logs)==len(run['round_receipts'])==run['round_count'],'round count')
    witness_sha=''
    for idx,(rec,w) in enumerate(zip(run['round_receipts'],logs),1):
        m=int(w['m'])
        need(w['points']==[list(t) for t in points],'captured point set')
        residues=w['residues']
        need(set(residues)=={str(p) for p in ps},'complete residue map')
        need(all(m%p==residues[str(p)] and 0<=residues[str(p)]<p for p in ps),'CRT residue')
        P=math.prod(ps)
        # independent closed-form CRT rather than iterative reconstruction
        need(sum(residues[str(p)]*(P//p)*pow(P//p,-1,p) for p in ps)%P==m,'CRT exact')
        need(all(hit(a,b,m,ps) for a,b in points),'not covered')
        covered+=len(points)
        miss=None
        for j in range(2000):
            cand=(cursor//20,cursor%20)
            cursor+=1
            if cand not in points and not hit(*cand,m,ps):
                miss=cand
                break
        points_sha=sha(sorted([a,b] for a,b in points))
        witness_sha=sha({'period':period,'round':idx,'points_sha256':points_sha,
                         'residues_sha256':sha([[p,residues[str(p)]] for p in ps]),
                         'crt_m_sha256':hashlib.sha256(str(m).encode()).hexdigest()})
        body={'round':idx,'point_count':len(points),'points_sha256':points_sha,
              'witness_sha256':witness_sha,'uncovered_point':list(miss) if miss else None,'prev_receipt_sha256':prev}
        prev=sha(body)
        need(rec=={**body,'receipt_sha256':prev},'round receipt')
        if miss is not None: points.append(miss)
        else: need(idx==len(logs),'premature end')
    need(prev==run['last_round_receipt_sha256'],'last digest')
    need(len(points)==run['final_point_count'],'terminal count')
    summary={'schema_version':'w99.cegar.receipt.v1','period':period,'prime_count':len(ps),'arithmetic_table_sha256':ar['table_sha256'],
     'genesis_receipt_sha256':sha(gen),'round_count':len(logs),'final_point_count':len(points),
     'final_points_sha256':sha(sorted([a,b] for a,b in points)),'final_witness_sha256':witness_sha,'last_round_receipt_sha256':prev,
     'final_commander4_cnf_sizing':run['commander4_sizing']}
    need(sha(summary)==run['cegar_receipt_sha256'],'summary digest')
    c=dimensions(points,ps)
    need((c['num_vars'],c['num_clauses'])==(run['commander4_sizing']['vars'],run['commander4_sizing']['clauses']),'terminal sizing')
    need(run['bounded_evidence_only'] is True and run['full_grid_excluded_certified'] is False,'scope')
    return {'period':period,'rounds':len(logs),'point_checks':covered,'primes':len(ps),'terminal_points':len(points),
           'last_appended_unsolved':bool(logs and run['round_receipts'][-1]['uncovered_point'] is not None),
           'outcome':run['outcome'],'sizing':run['commander4_sizing'],'chain_sha256':run['cegar_receipt_sha256']}

def run_all(out):
    import w100_decoupled_cegar_harness as h
    import w100_m1_arithmetic_freeze as m1
    original=h.binder.verify_crt_witness_arithmetic
    packets=[]
    for period in [55440,65520]:
        trace=[]
        def capture(points,primes,m_val,residue_map=None):
            trace.append({'points':[list(t) for t in points],'m':str(m_val),'residues':residue_map})
            return original(points,primes,m_val,residue_map)
        h.binder.verify_crt_witness_arithmetic=capture
        start=time.monotonic()
        result=h.run_decoupled_cegar(period,budget_sec=5)
        wall=time.monotonic()-start
        packet={'period':period,'arithmetic':m1.build_frozen_arithmetic(period),'receipt':result,'raw_witnesses':trace,'outer_wall_seconds':wall}
        packets.append(packet)
        print(replay(packet), 'outer seconds',wall,flush=True)
    h.binder.verify_crt_witness_arithmetic=original
    Path(out).write_text(json.dumps(packets,separators=(',',':'))+'\n')
if __name__=='__main__':
    if sys.argv[1]=='run':
        run_all(sys.argv[2])
    else:
        for pkt in json.loads(Path(sys.argv[2]).read_text()):
            print(json.dumps(replay(pkt),sort_keys=True))
