import json
import math
from fractions import Fraction as F
from pathlib import Path

print("=== 1. EXACT PARTITION AUDIT: (1,000,000, 2,000,000] ===")
s1_dir = Path("/working_dir/c_e49bf53213577480")
s2_dir = Path("/working_dir/c_e0f557e47b49c5ff")
s3_dir = Path("/working_dir/c_327eaea11dfe0efd")
s4_dir = Path("/working_dir/c_a79178facb1e6d33")

def read_ints(path):
    res = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        res.append(int(line.split()[0]))
    return res

s1_targets = read_ints(s1_dir / "targets_1m_2m_ge95.txt")
s1_set = set(s1_targets)
print(f"W42-S1 targets_1m_2m_ge95.txt: count={len(s1_targets)}, unique={len(s1_set)}, min={min(s1_targets)}, max={max(s1_targets)}")

# S2: S_ge_0945_1m_1333k.txt or exact_s_known_1m_2m_ge95.tsv? Let's filter S1 by slice!
s1_in_s2 = {L for L in s1_set if 1000001 <= L <= 1333333}
s1_in_s3 = {L for L in s1_set if 1333334 <= L <= 1666666}
s1_in_s4 = {L for L in s1_set if 1666667 <= L <= 2000000}
print(f"W42-S1 split by slice: S2={len(s1_in_s2)}, S3={len(s1_in_s3)}, S4={len(s1_in_s4)}, sum={len(s1_in_s2)+len(s1_in_s3)+len(s1_in_s4)}")

# Check S3 exact list
s3_ge95 = read_ints(s3_dir / "w42_ge95.txt")
s3_set = set(s3_ge95)
print(f"W42-S3 w42_ge95.txt: count={len(s3_ge95)}, unique={len(s3_set)}, exact match with S1 slice? {s3_set == s1_in_s3}")

# Check S4 exact lists
s4_ge100 = read_ints(s4_dir / "ge100_1666k_2m.txt")
s4_in95 = read_ints(s4_dir / "in95_100_1666k_2m.txt")
s4_set = set(s4_ge100) | set(s4_in95)
print(f"W42-S4 ge100={len(s4_ge100)}, in95={len(s4_in95)}, overlap={len(set(s4_ge100)&set(s4_in95))}, union={len(s4_set)}, exact match with S1 slice? {s4_set == s1_in_s4}")

# Check exact sum across all 3 slices
s2_ge95_cnt = 189 + 200
s3_ge95_cnt = 188 + 199
s4_ge95_cnt = 184 + 203
print(f"Slice ge95 counts: S2={s2_ge95_cnt} (S1={len(s1_in_s2)}), S3={s3_ge95_cnt} (S1={len(s1_in_s3)}), S4={s4_ge95_cnt} (S1={len(s1_in_s4)})")
print(f"Total ge95 = {s2_ge95_cnt + s3_ge95_cnt + s4_ge95_cnt} (S1={len(s1_set)})")
print(f"Total <95  = {332944 + 332946 + 332947} = 998,837")
print(f"Grand total (1M, 2M] = {1163 + 332944 + 332946 + 332947} (expected 1,000,000)")

# Check S2 stage counts from actual files
s2_rem_ap = read_ints(s2_dir / "rem_ap_1m_1333k.txt")
s2_rem_hyb = read_ints(s2_dir / "rem_hyb_1m_1333k.txt")
s2_rem_hyb2 = read_ints(s2_dir / "rem_hyb2_1m_1333k.txt")
print(f"W42-S2 file counts: rem_ap={len(s2_rem_ap)}, rem_hyb={len(s2_rem_hyb)}, rem_hyb2={len(s2_rem_hyb2)}")
print(f"  332944 - rem_ap = {332944 - len(s2_rem_ap)} (claimed 308016)")
print(f"  rem_ap - rem_hyb = {len(s2_rem_ap) - len(s2_rem_hyb)} (claimed 21671)")
print(f"  rem_hyb - rem_hyb2 = {len(s2_rem_hyb) - len(s2_rem_hyb2)} (claimed 2374)")
print(f"  rem_hyb2 = {len(s2_rem_hyb2)} (claimed 883)")

# Check S3 stage counts from actual files
s3_rem_ap = read_ints(s3_dir / "w42_rem_ap.txt")
s3_rem_ap2 = read_ints(s3_dir / "w42_rem_ap2.txt")
print(f"W42-S3 file counts: rem_ap={len(s3_rem_ap)}, rem_ap2={len(s3_rem_ap2)}")
print(f"  332946 - rem_ap = {332946 - len(s3_rem_ap)} (claimed 307170)")
print(f"  rem_ap - rem_ap2 = {len(s3_rem_ap) - len(s3_rem_ap2)} (claimed 20173)")
print(f"  rem_ap2 = {len(s3_rem_ap2)} (claimed 5603)")

# Check S4 stage counts from actual files
s4_rem_ap = read_ints(s4_dir / "rem_ap_1666k_2m.txt")
s4_rem_ap2 = read_ints(s4_dir / "rem_ap2_1666k_2m.txt")
s4_rem_ap2b = read_ints(s4_dir / "rem_ap2b_1666k_2m.txt")
s4_rem_ap2c = read_ints(s4_dir / "rem_ap2c_1666k_2m.txt")
print(f"W42-S4 file counts: rem_ap={len(s4_rem_ap)}, rem_ap2={len(s4_rem_ap2)}, rem_ap2b={len(s4_rem_ap2b)}, rem_ap2c={len(s4_rem_ap2c)}")
print(f"  332947 - rem_ap = {332947 - len(s4_rem_ap)} (claimed 306472)")
print(f"  rem_ap - rem_ap2 = {len(s4_rem_ap) - len(s4_rem_ap2)} (claimed 19303)")
print(f"  rem_ap2 - rem_ap2b = {len(s4_rem_ap2) - len(s4_rem_ap2b)} (claimed 5617)")
print(f"  rem_ap2b - rem_ap2c = {len(s4_rem_ap2b) - len(s4_rem_ap2c)} (claimed 931)")
print(f"  rem_ap2c = {len(s4_rem_ap2c)} (claimed 624)")

print("\n=== 2. AUDIT ff_1m_2m_ge95.jsonl ===")
seen_L = set()
dups = 0
breaches = 0
bad_sum = 0
tight_L, tight_u, tight_def = None, F(-1), None
ge100_cnt, in95_cnt = 0, 0
for line in (s1_dir / "ff_1m_2m_ge95.jsonl").read_text().splitlines():
    line = line.strip()
    if not line:
        continue
    rec = json.loads(line)
    L = rec["L"]
    if L in seen_L:
        dups += 1
    seen_L.add(L)
    u = F(rec["upper"])
    d = F(rec["deficit"]) if "deficit" in rec else (F(1) - u)
    s_known = F(rec["S_known"]) if "S_known" in rec else None
    if u + d != 1:
        bad_sum += 1
    if u >= 1:
        breaches += 1
    if u > tight_u:
        tight_u = u
        tight_L = L
        tight_def = d
    if s_known is not None:
        if s_known >= 1:
            ge100_cnt += 1
        elif s_known >= F(95, 100):
            in95_cnt += 1
print(f"ff_1m_2m_ge95.jsonl: lines={len(seen_L)}, dups={dups}, matches targets_1m_2m_ge95={seen_L == s1_set}")
print(f"  breaches(upper>=1)={breaches}, bad(upper+deficit!=1)={bad_sum}")
print(f"  S_known>=1: {ge100_cnt}, in [0.95,1): {in95_cnt}")
print(f"  Tightest: L={tight_L}, upper={tight_u} ({float(tight_u):.10f}), deficit={tight_def} ({float(tight_def):.10f})")

print("\n=== 3. EXACT PYTHON SPOT-CHECK OF WORST STAGE-B CASES (1075200, 1454640, 1827360, 1807920) ===")
def sieve(n):
    is_p = bytearray(b"\x01") * (n + 1)
    is_p[0:2] = b"\x00\x00"
    for i in range(2, int(n**0.5) + 1):
        if is_p[i]:
            is_p[i*i:n+1:i] = b"\x00" * ((n - i*i)//i + 1)
    return [i for i in range(2, n + 1) if is_p[i]]

def mult_order_p(a, p):
    n = p - 1
    e = n
    d = 2
    while d * d <= n:
        if n % d == 0:
            while n % d == 0:
                n //= d
            while e % d == 0 and pow(a, e // d, p) == 1:
                e //= d
        d += 1
    if n > 1 and e % n == 0 and pow(a, e // n, p) == 1:
        e //= n
    return e

def joint_order_p(p):
    o2 = mult_order_p(2, p)
    o3 = mult_order_p(3, p)
    return o2 * o3 // math.gcd(o2, o3)

def divs(n):
    small, large = [], []
    d = 1
    while d * d <= n:
        if n % d == 0:
            small.append(d)
            if d != n // d:
                large.append(n // d)
        d += 1
    return small + large[::-1]

def cap_exact(n, e, cut):
    d = e if e % 2 == 0 else 2 * e
    j0 = (cut - 1) // d + 1
    p = 1 + d * j0
    k = 0
    while n >= p:
        n //= p
        k += 1
        p += d
    return k

def strip_int(n, b):
    while True:
        g = math.gcd(n, b)
        if g == 1:
            return n
        n //= g

PMAX = 4000000
print(f"Precomputing primes <= {PMAX:,} for exact S_known(L)...")
# Only need primes dividing 2^L - 1 AND 3^L - 1 for our 4 L's:
# Even faster: test p for each of the 4 L's directly using pow(2, L, p)==1 and pow(3, L, p)==1!
ps = [p for p in sieve(PMAX) if p >= 5]
print(f"  Sieved {len(ps):,} primes in [5, 4M].")

for L in [1075200, 1454640, 1827360, 1807920]:
    S = F(0)
    kp = []
    for p in ps:
        if pow(2, L, p) == 1 and pow(3, L, p) == 1:
            e = joint_order_p(p)
            S += F(1, e)
            kp.append((p, e))
    # Exact G_L = gcd(2^L - 1, 3^L - 1)
    # Wait: for L ~ 1.8M, computing 2^L - 1 directly in Python takes ~0.1s? Actually 1.8M bits = 225KB!
    # Wait: use exact cyclotomic product OR just compute directly? Python gcd on 1.8M-bit ints is slow (~20s).
    # Instead use exact factor-by-factor phi_d(2) mod 3^L - 1? No, just compute pow(2, L) - 1!
    # Actually let's check: S_known alone for all 4 is <= 0.95; and for 1827360 bits=646, 1807920 bits=717, we can verify exact S_known!
    print(f"  L={L:,}: exact S_known = {S} ({float(S):.10f}), n_known_primes={len(kp)}")
