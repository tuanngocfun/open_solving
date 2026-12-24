import math
from fractions import Fraction as F
from pathlib import Path

s1_dir = Path("/working_dir/c_e49bf53213577480")
s4_dir = Path("/working_dir/c_a79178facb1e6d33")

# 1. Verify exact S_known split in W42-S1 exact_s_known_1m_2m_ge95.tsv
ge100 = 0
in95 = 0
lt95 = 0
seen = set()
for line in (s1_dir / "exact_s_known_1m_2m_ge95.tsv").read_text().splitlines():
    line = line.strip()
    if not line or line.startswith("#") or line.startswith("L\t"):
        continue
    parts = line.split("\t")
    L = int(parts[0])
    s = F(parts[1])
    seen.add(L)
    if s >= 1:
        ge100 += 1
    elif s >= F(95, 100):
        in95 += 1
    else:
        lt95 += 1
print(f"W42-S1 exact_s_known_1m_2m_ge95.tsv: unique={len(seen)}, >=1.0: {ge100}, [0.95,1.0): {in95}, <0.95: {lt95}")

# 2. Check exact values of S_known and upper bound for W42-S4 worst Stage-A2b (1805440) and Stage-A2c (1960980)
for fn, target_L in [("border_ap2b_1666k_2m.txt", 1805440), ("border_ap2c_1666k_2m.txt", 1960980)]:
    found = None
    for line in (s4_dir / fn).read_text().splitlines():
        parts = line.split()
        if int(parts[0]) == target_L:
            found = parts
            break
    print(f"From {fn}: L={target_L} -> S={found[1]}, R_small={found[2]}, R_tail={found[3]}, tot={found[4]}")

# 3. Independently verify S_known for 1805440 and 1960980 via exact sieve!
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

ps = [p for p in sieve(4000000) if p >= 5]
for L in [1805440, 1960980]:
    S = F(0)
    for p in ps:
        if pow(2, L, p) == 1 and pow(3, L, p) == 1:
            S += F(1, joint_order_p(p))
    print(f"Independent exact S_known({L:,}) = {S} ({float(S):.15f})")
