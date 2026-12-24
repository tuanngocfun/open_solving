import json
import math
from fractions import Fraction as F
from pathlib import Path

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

print("=== 1. EXACT PARTITION AUDIT: (2,000,000, 3,000,000] ===")
s1_targets = read_ints(s1_dir / "targets_2m_3m_ge95.txt")
s1_set = set(s1_targets)
print(f"W43-S1 targets_2m_3m_ge95.txt: count={len(s1_targets)}, unique={len(s1_set)}, min={min(s1_targets)}, max={max(s1_targets)}")

s1_in_s2 = {L for L in s1_set if 2000001 <= L <= 2333333}
s1_in_s3 = {L for L in s1_set if 2333334 <= L <= 2666666}
s1_in_s4 = {L for L in s1_set if 2666667 <= L <= 3000000}
print(f"W43-S1 split by slice: S2={len(s1_in_s2)}, S3={len(s1_in_s3)}, S4={len(s1_in_s4)}, sum={len(s1_in_s2)+len(s1_in_s3)+len(s1_in_s4)}")

# Check S3 exact list
s3_ge95 = read_ints(s3_dir / "w43_ge95.txt")
s3_set = set(s3_ge95)
print(f"W43-S3 w43_ge95.txt: count={len(s3_ge95)}, unique={len(s3_set)}, exact match with S1? {s3_set == s1_in_s3} (missing={len(s1_in_s3-s3_set)}, extra={len(s3_set-s1_in_s3)})")

# Check S4 exact lists
s4_ge100 = read_ints(s4_dir / "w43_ge100.txt")
s4_in95 = read_ints(s4_dir / "w43_in95_100.txt")
s4_set = set(s4_ge100) | set(s4_in95)
print(f"W43-S4 w43_ge100={len(s4_ge100)}, w43_in95_100={len(s4_in95)}, overlap={len(set(s4_ge100)&set(s4_in95))}, union={len(s4_set)}, exact match with S1? {s4_set == s1_in_s4}")

# Check S2/S3/S4 file-level identities
s2_sum = 190 + 191 + 307047 + 25135 + 770
s3_sum = 183 + 189 + 306633 + 20712 + 4725 + 479 + 412
s4_sum = 188 + 202 + 306255 + 25743 + 946
s3_rem_ap = read_ints(s3_dir / "w43_rem_ap.txt")
s3_rem_ap2 = read_ints(s3_dir / "w43_rem_ap2.txt")
s3_rem_a2b = read_ints(s3_dir / "w43_rem_a2b.txt")
s3_rem_a2c = read_ints(s3_dir / "w43_rem_a2c.txt")
print(f"W43-S3 rem files: ap={len(s3_rem_ap)}, ap2={len(s3_rem_ap2)}, a2b={len(s3_rem_a2b)}, a2c={len(s3_rem_a2c)}")
print(f"  stageA={332961-len(s3_rem_ap)} (306633), stageA2={len(s3_rem_ap)-len(s3_rem_ap2)} (20712), stageA2b={len(s3_rem_ap2)-len(s3_rem_a2b)} (4725), stageA2c={len(s3_rem_a2b)-len(s3_rem_a2c)} (479), stageB={len(s3_rem_a2c)} (412)")

s4_rem_ap = read_ints(s4_dir / "w43_rem_ap.txt")
s4_rem_ap2 = read_ints(s4_dir / "w43_rem_ap2.txt")
s4_rem_ap2b = read_ints(s4_dir / "w43_rem_ap2b.txt")
s4_rem_ap2c = read_ints(s4_dir / "w43_rem_ap2c.txt")
print(f"W43-S4 rem files: ap={len(s4_rem_ap)}, ap2={len(s4_rem_ap2)}, ap2b={len(s4_rem_ap2b)}, ap2c={len(s4_rem_ap2c)}")
print(f"  stageA={332944-len(s4_rem_ap)} (306255), stageA2={len(s4_rem_ap)-len(s4_rem_ap2)} (18296), stageA2b={len(s4_rem_ap2)-len(s4_rem_ap2b)} (5806), stageA2c={len(s4_rem_ap2b)-len(s4_rem_ap2c)} (1641), stageB={len(s4_rem_ap2c)} (946)")

print(f"Slice sums: S2={s2_sum} (333333), S3={s3_sum} (333333), S4={s4_sum} (333334)")
print(f"Grand total: 2,000,000 + {len(s1_set)} + 332,952 + 332,961 + 332,944 = {2000000 + len(s1_set) + 332952 + 332961 + 332944}")

print("\n=== 2. AUDIT ff_2m_3m_ge95.jsonl (1,143 items) ===")
items = []
seen = set()
dups = 0
not_excl = 0
breaches = 0
bad_sum = 0
for line in (s1_dir / "ff_2m_3m_ge95.jsonl").read_text().splitlines():
    line = line.strip()
    if not line:
        continue
    rec = json.loads(line)
    L = rec["L"]
    if L in seen:
        dups += 1
    seen.add(L)
    if not rec.get("excluded", False):
        not_excl += 1
    u = F(rec["upper"])
    d = F(rec["deficit"])
    if u >= 1:
        breaches += 1
    if u + d != 1:
        bad_sum += 1
    items.append((u, d, L))
items.sort(reverse=True)
print(f"lines={len(items)}, unique={len(seen)}, dups={dups}, matches targets_2m_3m_ge95={seen == s1_set}")
print(f"not_excluded={not_excl}, breaches(upper>=1)={breaches}, bad(upper+deficit!=1)={bad_sum}")
print("Top-5 tightest:")
for u, d, L in items[:5]:
    print(f"  L={L:,}: upper={u} ({float(u):.10f}), deficit={d} ({float(d):.10f})")

print("\n=== 3. INDEPENDENT EXACT S_known(L) AT P = 6,000,000 ===")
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

PMAX = 6000000
ps = [p for p in sieve(PMAX) if p >= 5]
print(f"Sieved {len(ps):,} primes in [5, 6,000,000]")

spot_Ls = [2948400, 2162160, 2226000, 2488320, 2735460, 2481984]
for L in spot_Ls:
    S = F(0)
    for p in ps:
        if pow(2, L, p) == 1 and pow(3, L, p) == 1:
            S += F(1, joint_order_p(p))
    print(f"  L={L:,}: exact S_known = {S} ({float(S):.10f})")
