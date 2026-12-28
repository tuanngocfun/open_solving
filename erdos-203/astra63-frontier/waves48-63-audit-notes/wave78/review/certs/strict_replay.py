"""Independent stdlib-only validation of shipped residual products and certificates.
Compare every row against the pinned W77 independent arithmetic ledger.
No executable imports from source. Factorization is verified, not regenerated.
"""
import copy
import hashlib
import json
import math
from pathlib import Path
import sys

def fail(message):
    raise ValueError(message)

def req(condition, message):
    if not condition:
        fail(message)

def strict_json(path):
    def no_duplicate(pairs):
        d = {}
        for k, v in pairs:
            req(k not in d, "duplicate JSON key")
            d[k] = v
        return d
    return json.loads(path.read_text(), object_pairs_hook=no_duplicate)

def dec(s):
    req(type(s) is str and s.isascii() and s.isdecimal() and str(int(s)) == s, "noncanonical natural")
    return int(s)

def positive(n):
    req(type(n) is int and n > 0, "nonpositive or noninteger")
    return n

def mr64(n):
    # Different deterministic basis from the source: the standard seven-base
    # 64-bit Miller–Rabin set, checked against the source's 12-base result.
    if not 2 <= n < 2**64:
        return False
    if n % 2 == 0:
        return n == 2
    s = ((n-1) & -(n-1)).bit_length() - 1
    d = (n-1) >> s
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        a = a % n
        if a == 0:
            continue
        residues = [pow(a, d, n)]
        for _ in range(1,s):
            residues.append(pow(residues[-1],2,n))
        if residues[0] != 1 and n-1 not in residues:
            return False
    return True

def verify_cert(c, expected):
    n = dec(c["n"])
    req(n == expected and type(c["bits"]) is int and c["bits"] == n.bit_length(), "bad n/bits")
    if c["method"] == "det_mr_64":
        req(set(c) == {"n", "bits", "method"}, "base fields")
        req(mr64(n), "composite MR leaf")
        return 1
    req(c["method"] == "pocklington_n_minus_1", "method")
    req(n >= 2**64 and n % 2 == 1, "Pocklington range")
    req(set(c) == {"method", "n", "bits", "nm1_factors", "witnesses", "sub_certs"}, "fields")
    factors, witnesses, subs = [c[k] for k in ("nm1_factors","witnesses","sub_certs")]
    req(set(factors) == set(witnesses) == set(subs), "key sets")
    product = 1
    count = 1
    for k,e in factors.items():
        q = dec(k)
        req(2 <= q < n, "bad q")
        product *= q**positive(e)
        a = positive(witnesses[k])
        req(1 < a < n, "witness range")
        req(pow(a,n-1,n)==1, "Fermat")
        req(math.gcd(pow(a,(n-1)//q,n)-1,n)==1, "witness gcd")
        count += verify_cert(subs[k],q)
    req(product == n-1 and product*product > n, "factorization of n-1")
    return count

def replay(p, logged):
    req(p["gen_sha256"] == "69e502a9421bd3ee49f93fc7ab90af40e154787abad5921e55d15cc5145569cd", "generator hash")
    entries = p["row_factorizations"]
    req(len(entries) == 45, "row count")
    rowkeys = {r['row'] for r in logged if int(r['residual'])>1}
    req(len(logged)==48 and len(rowkeys)==45, "ledger counts")
    matches={r["row"]:r for r in logged if int(r["residual"])>1}
    primes=set()
    used=set()
    for r in entries:
        row = positive(r["row"])
        req(row not in used and row in matches, "duplicate/unexpected row")
        used.add(row)
        residual=dec(r["residual"])
        req(residual==int(matches[row]["residual"]) and r["shape"]==matches[row]["shape"], "ledger mismatch")
        req(residual.bit_length() == r["residual_bits"], "bits mismatch")
        req(r["square_mult"] == (2 if math.isqrt(residual)**2==residual else 1), "square metadata mismatch")
        product=1
        for q_s,e in r["factors"].items():
            q=dec(q_s)
            req(q>19, "bad stripped factor")
            product*=q**positive(e)
            primes.add(q)
        req(product==residual, "row product mismatch")
    req(used==rowkeys, "missing row")
    large={p for p in primes if p>=2**64}
    small=primes-large
    req(all(mr64(p) for p in small), "composite small factor")
    certs=p["pocklington_certs_gt64"]
    req(set(map(dec,certs))==large,"set of certificate keys")
    nodes=sum(verify_cert(c,dec(k)) for k,c in certs.items())
    return {"rows":len(used),"distinct_primes":len(primes),"small":len(small),"large":len(large),"nodes":nodes,
            "max_prime_bits":max(primes).bit_length(),"max_row_bits":max(dec(r["residual"]).bit_length() for r in entries)}

def main():
    src=Path(sys.argv[1])
    base=Path(sys.argv[2])
    path=base/"wave77/review/residual/residual-independent.log"
    req(hashlib.sha256(path.read_bytes()).hexdigest()=="5ea000371404bc6b046c0eefc65963b63fa9f6f03499a642c6dbf52fcd0bce66","W77 log hash")
    logged=[json.loads(l) for l in path.read_text().splitlines() if l.startswith("{")]
    gen=base/"wave65/review/derived-h3/certify_beta11_h3_all_minors.py"
    p = strict_json(src)
    req(hashlib.sha256(gen.read_bytes()).hexdigest()==p["gen_sha256"],"generator file hash")
    result=replay(p,logged)
    mutations=[]
    def trial(name, change):
        o=copy.deepcopy(p)
        change(o)
        try:
            replay(o,logged)
        except (ValueError,KeyError,TypeError):
            mutations.append(name)
        else:
            fail("accepted mutation "+name)
    def root(o):
        return next(iter(o["pocklington_certs_gt64"].values()))
    trial("row deletion", lambda o:o["row_factorizations"].pop())
    trial("duplicate row",lambda o:o["row_factorizations"].__setitem__(1,o["row_factorizations"][0]))
    trial("factor exponent",lambda o:o["row_factorizations"][0]["factors"].__setitem__(next(iter(o["row_factorizations"][0]["factors"])),2))
    trial("bits metadata",lambda o:root(o).__setitem__("bits",0))
    trial("witness substitution",lambda o:root(o)["witnesses"].__setitem__("2",1))
    trial("child mismatch",lambda o:root(o)["sub_certs"]["2"].__setitem__("n","3"))
    trial("missing subcert",lambda o:root(o)["sub_certs"].pop("2"))
    trial("alias key",lambda o:root(o)["nm1_factors"].__setitem__("02",2))
    trial("float exponent",lambda o:root(o)["nm1_factors"].__setitem__("2",2.5))
    trial("certificate root drop",lambda o:o["pocklington_certs_gt64"].pop(next(iter(o["pocklington_certs_gt64"]))))
    req(not mr64(341550071728321),"known pseudoprime")
    req(not mr64(3825123056546413051),"known pseudoprime")
    req(mr64(18446744073709551557),"largest 64-bit prime")
    print(json.dumps({"status":"PASS",**result,"mutations_rejected":mutations,"MR_boundaries":"PASS"},sort_keys=True))
if __name__=="__main__":
    main()
