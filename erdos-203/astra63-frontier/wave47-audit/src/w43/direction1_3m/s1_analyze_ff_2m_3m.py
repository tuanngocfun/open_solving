from fractions import Fraction as F
from pathlib import Path
import json

def need(cond, msg):
    if not cond:
        raise ValueError(msg)

s_map = {}
for line in Path("exact_s_known_2m_3m_ge95.tsv").read_text().splitlines():
    L_s, s_frac, _ = line.split("\t")
    s_map[int(L_s)] = F(s_frac)

targets = [int(x) for x in Path("targets_2m_3m_ge95.txt").read_text().splitlines() if x.strip()]
rows = [json.loads(line) for line in Path("ff_2m_3m_ge95.jsonl").read_text().splitlines()]

need(len(rows) == len(targets) == 1143, f"Count mismatch: {len(rows)} vs {len(targets)}")
need(sorted(r["L"] for r in rows) == sorted(targets), "Target L set mismatch")

parsed = []
holds = []
for r in rows:
    L = r["L"]
    s = s_map[L]
    upper = F(r["upper"])
    known_upper = F(r["known_upper"])
    deficit = F(r["deficit"])
    res_upper = upper - known_upper
    need(upper + deficit == F(1, 1), f"upper+deficit != 1 for L={L}")
    need(bool(r["excluded"]) == (upper < F(1, 1)), f"excluded flag mismatch for L={L}")
    rec = dict(
        L=L, s=s, upper=upper, known_upper=known_upper,
        res_upper=res_upper, deficit=deficit, excluded=r["excluded"],
        core=r["core"], residual_orders=r["residual_orders"],
    )
    parsed.append(rec)
    if not r["excluded"]:
        holds.append(rec)

ge100 = [x for x in parsed if x["s"] >= F(1, 1)]
b95_100 = [x for x in parsed if x["s"] < F(1, 1)]

print(f"Total certified: {len(parsed)} | Excluded: {len(parsed)-len(holds)} | HOLD (upper >= 1): {len(holds)}")
for label, grp in [(">= 1.0", ge100), ("[0.95, 1.0)", b95_100)]:
    ex = sum(1 for x in grp if x["excluded"])
    hd = len(grp) - ex
    mx_u = max(x["upper"] for x in grp)
    mx_r = max(x["res_upper"] for x in grp)
    print(f"  S_known {label:11s}: total={len(grp):3d}, excluded={ex:3d}, HOLD={hd}, max_upper={float(mx_u):.12f}, max_res_upper={float(mx_r):.12f}")

for name, lo, hi in [
    ("(2,000,000, 2,333,333]", 2000001, 2333333),
    ("(2,333,333, 2,666,666]", 2333334, 2666666),
    ("(2,666,666, 3,000,000]", 2666667, 3000000),
]:
    grp = [x for x in parsed if lo <= x["L"] <= hi]
    g1 = sum(1 for x in grp if x["s"] >= F(1, 1))
    g2 = len(grp) - g1
    hd = sum(1 for x in grp if not x["excluded"])
    print(f"  Slice {name}: >=1.0={g1}, [0.95,1.0)={g2}, HOLD={hd}")

max_res = max(parsed, key=lambda x: x["res_upper"])
print(f"\nMax res_upper across all 1143 periods: L={max_res['L']}, res_upper={max_res['res_upper']} ({float(max_res['res_upper']):.15f})")

print("\nTop 5 tightest periods (sorted by descending upper):")
for i, x in enumerate(sorted(parsed, key=lambda z: z["upper"], reverse=True)[:5], 1):
    print(f"  #{i}: L={x['L']} | excluded={x['excluded']} | S_known={float(x['s']):.12f} | res_orders={x['residual_orders']} | core={x['core']}")
    print(f"      upper       = {x['upper']}  ({float(x['upper']):.12f})")
    print(f"      known_upper = {x['known_upper']}  ({float(x['known_upper']):.12f})")
    print(f"      res_upper   = {x['res_upper']}  ({float(x['res_upper']):.12f})")
    print(f"      deficit     = {x['deficit']}  ({float(x['deficit']):.12f})")
