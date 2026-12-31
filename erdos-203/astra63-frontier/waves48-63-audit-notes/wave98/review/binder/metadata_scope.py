"""Verify type/scope consistency of mathematical certificate metadata."""
import os,sys,copy,json
sys.path.insert(0, os.environ.get("W98_SOURCE", "."))
import w98_compact_amo_binder as b
x=b.build_signed_bundle(12,b.VERIFIED_MINIMAL_UNSAT_CORES[12])
fields=[('schema_version','other'),('primes',[]),('gcd_bit_length',99),('g_sha256','not-a-digest'),('num_vars',0),('num_primary_vars',0),('num_aux_vars',0),('num_clauses',0),('aux_namespace',{}),('period',12.5)]
out={}
for k,v in fields:
    y=copy.deepcopy(x);y[k]=v
    out[k]=b.verify_bound_bundle(y)['status']
print(json.dumps(out,indent=2))
