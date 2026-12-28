"""Recompute corrected branch-support gcds for seven composite R4 cases
in which the pinned W65 producer truncates an A reciprocal moment. Changes
only the indicated W5/W6 linear inactive-column terms; does not prove full H3.
"""
import argparse, hashlib, json, math, types
from pathlib import Path

def main():
    p=argparse.ArgumentParser();p.add_argument('generator',type=Path);p.add_argument('ledger',type=Path)
    args=p.parse_args()
    raw=args.generator.read_bytes()
    if hashlib.sha256(raw).hexdigest()!='69e502a9421bd3ee49f93fc7ab90af40e154787abad5921e55d15cc5145569cd': raise ValueError('pin')
    s=raw.decode()
    def edit(old,new):
        nonlocal s
        if s.count(old)!=1:raise ValueError(old)
        s=s.replace(old,new)
    edit('ps, cof = strip_and_factor(n, use_gnu_factor=use_gnu_factor, use_ecm=True)','ps, cof = witness(label, n)')
    edit('    used_w5 = False','    global expected_cof4\n    require(cof4==expected_cof4,"R4 cofactor mismatch")\n    used_w5 = False')
    edit('            rhs5_z.append(prem_z(-val, fp))','''            if alpha < 5:
                # For h1=0, |A|=4, E5=-h5+2*h2*h3=0.
                h5a = prem_z(2 * v2[0] * u3[0], fp)
                val = val + prem_z(h5a * dict_to_poly_z(m5_d[t][0]), fp)
            rhs5_z.append(prem_z(-val, fp))''')
    edit('                    rhs6_z.append(prem_z(-val, fp))','''                    if alpha < 6:
                        # v3=0, h1=0, E6=-h6+2*h2*h4-h2^3=0.
                        h6a_d4 = prem_z(2 * v2[0] * v4_d4[0] - d4 * v2[0]**3, fp)
                        val = val + prem_z(h6a_d4 * dict_to_poly_z(m6_d[t][0]), fp)
                    rhs6_z.append(prem_z(-val, fp))''')
    edit('            add_int_primes("lcm(g_nz,g_z)", g_union)','            return (g_nz,g_z,g_union)')
    mod=types.ModuleType('w74_corrected_branch');mod.__file__=str(args.generator);exec(compile(s,str(args.generator),'exec'),mod.__dict__)
    cases=mod.enumerate_h3_outside_k0()
    rows=[json.loads(l) for l in args.ledger.read_text().splitlines()]
    for case,rec in zip(cases,rows):
        tup,fp,_=case
        if list(tup)!=rec['tup']:raise ValueError('tuple')
        vals={l:(n,fs,k) for l,n,fs,k in rec['factor_inputs']}
        _,_,cof=vals['R4_small_or_prime']
        if not (cof>1 and tup[0]<6):continue
        mod.expected_cof4=cof
        def witness(label,n):
            if label not in vals:raise ValueError(label)
            orig,fs,c=vals[label]
            if abs(int(n))!=orig or math.prod(int(q)**e for q,e in fs.items())*c!=orig:raise ValueError(label)
            return set(map(int,fs)),c
        mod.witness=witness
        nz,z,union=mod.analyze_h3_factor_z(*tup,fp)
        print(rec['row'],tup,'old_union',vals['lcm(g_nz,g_z)'][0],'new_nz',nz,'new_z',z,'new_union',union,flush=True)

if __name__=='__main__':main()
