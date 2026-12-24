from fractions import Fraction as F
from math import isqrt
from pathlib import Path

def need(cond, msg):
    if not cond:
        raise ValueError(msg)

def divs(n):
    ds = [d for d in range(1, isqrt(n) + 1) if n % d == 0]
    return sorted(set(ds + [n // d for d in ds]))

count_e = {}
for line in Path("count_e_2m_4m.txt").read_text().splitlines():
    e_s, c_s = line.split()
    count_e[int(e_s)] = int(c_s)

cands = [int(x) for x in Path("candidates_1m_2m_ge0949.txt").read_text().splitlines() if x.strip()]

slices = [
    {"name": "(1,000,000, 1,333,333]", "lo": 1000001, "hi": 1333333, "ge100": 0, "b95_100": 0, "lt095": 0},
    {"name": "(1,333,333, 1,666,666]", "lo": 1333334, "hi": 1666666, "ge100": 0, "b95_100": 0, "lt095": 0},
    {"name": "(1,666,666, 2,000,000]", "lo": 1666667, "hi": 2000000, "ge100": 0, "b95_100": 0, "lt095": 0},
]

boundaries = [F(95, 100), F(1, 1)]
min_dist = {b: None for b in boundaries}
near_1e5 = []
ge95 = []

for L in cands:
    s = F(0)
    for e in divs(L):
        c = count_e.get(e, 0)
        if c:
            s += F(c, e)
    for b in boundaries:
        dist = abs(s - b)
        if min_dist[b] is None or dist < min_dist[b][0]:
            min_dist[b] = (dist, L, s)
        if dist < F(1, 10**5):
            near_1e5.append((L, str(b), float(s), float(dist)))
    idx = 0 if L <= 1333333 else (1 if L <= 1666666 else 2)
    if s >= F(1, 1):
        slices[idx]["ge100"] += 1
        ge95.append((L, s))
    elif s >= F(95, 100):
        slices[idx]["b95_100"] += 1
        ge95.append((L, s))
    else:
        slices[idx]["lt095"] += 1

need(len(near_1e5) == 0, f"Found near-boundary cases (<1e-5): {near_1e5}")

ge95.sort()
Path("targets_1m_2m_ge95.txt").write_text("\n".join(str(L) for L, _ in ge95) + "\n")
with open("exact_s_known_1m_2m_ge95.tsv", "w") as out:
    for L, s in ge95:
        out.write(f"{L}\t{s}\t{float(s):.15f}\n")

print(f"EXACT Fraction verification on {len(cands)} candidates (S_known >= 0.949):")
t_ge100 = t_b95 = 0
for sl in slices:
    n_tot = sl["hi"] - sl["lo"] + 1
    lt95_all = n_tot - sl["ge100"] - sl["b95_100"]
    print(f"  {sl['name']}: >=1.0={sl['ge100']}, [0.95,1.0)={sl['b95_100']}, <0.95={lt95_all}, sum={sl['ge100']+sl['b95_100']+lt95_all}")
    t_ge100 += sl["ge100"]
    t_b95 += sl["b95_100"]
t_lt95 = 1000000 - t_ge100 - t_b95
print(f"  TOTAL: >=1.0={t_ge100}, [0.95,1.0)={t_b95}, >=0.95={len(ge95)}, <0.95={t_lt95}, sum={t_ge100+t_b95+t_lt95}")
print(f"  Near 0.95 or 1.0 (<1e-5): {len(near_1e5)}")
for b in boundaries:
    dist, L, s = min_dist[b]
    print(f"  Closest to {b}: L={L}, |S - {b}| = {float(dist):.6e} (S={float(s):.12f})")
