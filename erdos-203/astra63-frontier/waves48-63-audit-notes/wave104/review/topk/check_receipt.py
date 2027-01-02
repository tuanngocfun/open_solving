import json,math,pathlib
D=pathlib.Path(__file__).resolve().parent
fx=json.loads((D/'../../source/w104_track1_fixtures.json').read_text())
stock=json.loads((D/'../../source/track1_per_center_topk_report.json').read_text())
gcd={int(row.split()[0]):row.split() for row in (D/'gcd_receipt.txt').read_text().splitlines()}
pool_rows=[]
for L,toks in gcd.items():
 ps=[tuple(map(int,t.split(':'))) for t in toks[2:-1]]
 expected=set(fx['pinned_pools'][str(L)]['pool_primes'])
 expected.update(next(c['w101_omitted_primes'] for c in fx['hybrid_cases'] if c['L']==L))
 if toks[-1]!='residual=1' or len(ps)!=len(expected) or {p for p,v in ps}!=expected or any(v<1 or p<2 or any(p%d==0 for d in range(2,math.isqrt(p)+1)) for p,v in ps):raise ValueError((L,'incorrect complete pool'))
 val=math.prod(p**v for p,v in ps)
 if val.bit_length()!=int(toks[1]):raise ValueError((L,'bits'))
 pool_rows.append(dict(L=L,prime_count=len(ps),bitlength=val.bit_length(),factor_residual=1,deterministic_trial_division=True))
rows=[]
for raw,s in zip((D/'finite_receipt.txt').read_text().splitlines(),stock['cases'],strict=True):
 L,qmin,heavy,centers,ft,ff,kt,bt,bft,kf,bf,bff=map(int,raw.split())
 result=dict(L=L,q_min=qmin,heavy_cand_count_full=heavy,fixed_list_trunc_B=ft,fixed_list_full_B=ff,universal_K_max_trunc=kt,universal_B_at_K_max_trunc=bt,universal_B_at_K_max_plus1_trunc=bft,universal_K_max_full_w101=kf,universal_B_at_K_max_full_w101=bf,universal_B_at_K_max_plus1_full_w101=bff)
 if not all(s[k]==v for k,v in result.items()) or centers!=2880:raise ValueError((result,s))
 result['centers']=centers;rows.append(result)
if len(rows)!=4 or len(pool_rows)!=3:raise ValueError('incomplete')
result=dict(status='PASS',method='independent std::bitset residual fibre maxima, full sieve to 200000; direct GMP powers and GCD; exact trial division',pools=pool_rows,rows=rows,scope='finite 40x50; all K-subsets of primes (q_min,200000] outside verified full P_L; conditional K; no global covering claim')
(D/'receipt.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
