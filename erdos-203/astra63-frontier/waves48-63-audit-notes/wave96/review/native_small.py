import math,json,sys
if len(sys.argv) != 2:
    raise SystemExit("usage: native_small.py INCOMING_W96_DIR")
sys.path.insert(0,sys.argv[1])
import w96_native_gcd_engine as n
import gmpy2
lib=n._load_libgmp()
N=0
for k in range(1,513):
    oracle=math.gcd((1<<k)-1,3**k-1)
    for a,b in (n._dual_gcd_gmpy2(gmpy2,k),n._dual_gcd_libgmp(lib,k),n._dual_gcd_pure_python(k)):
        if a!=b or a!=oracle: raise RuntimeError(k)
        N+=1
for k in (0,-1,True,1.0,"12",None):
    if n.compute_exact_joint_gcd(k)["status"]!="REJECT":raise RuntimeError(k)
for k in (10001,10920000,25000000):
    if n.compute_exact_joint_gcd(k,allow_native=False)["status"]!="HOLD":raise RuntimeError(k)
if n.compute_exact_joint_gcd(25000001)["status"]!="HOLD":raise RuntimeError("cap")
print(json.dumps(dict(small_periods=512,backend_order_pairs=N,nonpositive_wrong_type_reject=6,native_off_hold=3,cap_hold=1,gmpy2_version=gmpy2.version(),gmpy2_native_gmp=gmpy2.mp_version())))
