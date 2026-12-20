import sys, time, json
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
from math import gcd

base = Path('/working_dir/c_d1babfb18badf0f7/artifacts/file_generation/ttl=63d/intermediate/mixed_tail/mod3_release')
sys.path[:0] = [str(base/'publish/replay/mod144'), str(base/'mod3_next')]

import frontier_base as f
from tail144 import exact_tail
from verify144 import max_splits, S
from anchor_projection import solve

def diag_synth(W_real, far, split):
    out = []
    for g in range(3):
        vals = W_real[g]
        fg = far[g]
        n_gt = sum(1 for v in vals if v > fg)
        n_ge = sum(1 for v in vals if v >= fg)
        sp = split[g]
        synth_used = max(0, sp - n_ge)
        out.append({
            'split': int(sp),
            'real_total': int(len(vals)),
            'real_gt_far': int(n_gt),
            'real_ge_far': int(n_ge),
            'synth_used': int(synth_used),
            'far': int(fg),
        })
    return out

def smaller(t):
    g, a, b = t
    h = gcd(g, 36 * (a + 2 * b))
    return h, a % h, b % h

def translate_tails(coeffs):
    return [
        (grp, u, c * u[0])
        for (grp, g), c in sorted(coeffs.items())
        for u in sorted(set(map(smaller, f.primitive_type(g))))
    ]

t_start = time.time()
E_TARGET = 125000
raw40 = exact_tail(f.fl, 40000)[0]
rawE = exact_tail(f.fl, E_TARGET)[0]
th = {k: min(F(9, 10) * raw40[k], rawE[k]) for k in raw40}
extra = tuple(sorted(tuple(x) for x in json.loads(Path('/tmp/wave3/extra_allgroups_highE.json').read_text())))
tail5 = f.tails_for(th)
tail6 = translate_tails(th)
R0 = f.finite_profiles(extra)
meta = json.loads(Path('/tmp/wave3/build_meta.json').read_text())
print(f"Loaded all-groups {E_TARGET}: extra={len(extra)} genuine primes, R0={len(R0)} profiles ({time.time()-t_start:.2f}s)", flush=True)

summary = {
    'E_target': E_TARGET,
    'H_guard': meta['H_guard'],
    'guard_pass': meta['guard_pass'],
    'shapes_125k': meta['shapes_125k'],
    'shapes_by_b': meta['shapes_by_b'],
    'extra_count': len(extra),
    'primes_by_b': meta['primes_total_by_b'],
    'build_time_s': meta['build_time_s'],
    'R0_count': len(R0),
    'S': S,
    'baseline_100k': {
        'cube_uniform': 4577,
        'sixth_power': 7439,
        'twelfth6': 9036,
    },
}

# 1. CUBE (UNIFORM, 16x32)
t0 = time.time()
ranks_u = {}
details_u = {}
upper_hi = 15000
for r in f.orbit_reps(True):
    cells = f.safe_cells(True, r)
    total = len(cells)
    @lru_cache(None)
    def mass_u(t, lock):
        h, a, b = t
        vals = [0] * h
        for k, l in cells:
            vals[(a * k + b * l) % h] += 1
        return max(vals[j] for j in f.admissible(t, True, lock))
    def cap_u(c, t, lock):
        return -(-(c.numerator * mass_u(t, lock) * S) // (c.denominator * total))
    far = [0, 0, 0]
    for grp, t, c in tail5:
        far[grp] = max(far[grp], cap_u(c, t, False))
    W_real = [[cap_u(c, t, lock) for p, e, g, t, c, lock in R0 if g == grp] for grp in range(3)]
    W = [W_real[g] + [far[g]] * upper_hi for g in range(3)]
    assert max_splits(W, upper_hi)[0] >= S * S
    lo, hi = 0, upper_hi
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if max_splits(W, mid)[0] < S * S:
            lo = mid
        else:
            hi = mid
    at_lo = max_splits(W, lo)
    at_hi = max_splits(W, hi)
    ranks_u[r] = lo
    details_u[r] = (lo, at_lo, at_hi, diag_synth(W_real, far, at_lo[1]), diag_synth(W_real, far, at_hi[1]))

ans_u, masks_u = solve(True, ranks_u, keep5=False)
dt_u = time.time() - t0
worst_u = min(ranks_u, key=ranks_u.get)
d_u = details_u[worst_u]
lb_u = ans_u[0] + 1
print(f"\n[1. CUBE UNIFORM] LB={lb_u} (vs 100k: 4577, delta=+{lb_u-4577}), ans={ans_u}, time={dt_u:.2f}s", flush=True)
print(f"  worst orbit: {worst_u} rank={d_u[0]} | at_lo={d_u[1]} | at_hi={d_u[2]}", flush=True)
print(f"  synth at_lo: {d_u[3]}", flush=True)
summary['cube_uniform'] = {
    'LB': int(lb_u),
    'delta_vs_100k': int(lb_u - 4577),
    'ans': list(ans_u),
    'time_s': round(dt_u, 2),
    'worst_orbit': list(worst_u),
    'rank_lo': int(d_u[0]),
    'at_lo': [int(d_u[1][0]), [int(x) for x in d_u[1][1]]],
    'at_hi': [int(d_u[2][0]), [int(x) for x in d_u[2][1]]],
    'synth_at_lo': d_u[3],
    'synth_at_hi': d_u[4],
}

# 2. 6TH-POWER (2 orbits)
t0 = time.time()
s6_cubes = [(0, 3, 0, 9, 0), (0, 3, 6, 9, 0)]
results6 = []
for rep in s6_cubes:
    cells = f.safe_cells(True, rep)
    weights = [1] * len(cells)
    total = sum(weights)
    @lru_cache(None)
    def mass6(u, d, r, lock):
        h, a, b = u
        vals = [0] * h
        for (k, ell), w in zip(cells, weights):
            vals[(a * k + b * ell) % h] += w
        return max([0] + [vals[t] for t in range(r, h, d) if (not lock or h % 3 or t % 3 == 0)])
    def cap6(c, u, d, r, lock):
        return -(-(c.numerator * mass6(u, d, r, lock) * S) // (c.denominator * total))
    far = [0, 0, 0]
    for grp, u, c in tail5:
        far[grp] = max(far[grp], cap6(c, u, 1, 0, False))
    W_real = [[] for _ in range(3)]
    for p, e, grp, u, c, lock in R0:
        d = gcd(2, p - 1)
        v = gcd(d, (p - 1) // e)
        if (p - 1) // 2 % v:
            continue
        d = gcd(u[0], d // v)
        phase = (e // 2) % d
        W_real[grp].append(cap6(c, u, d, phase, lock))
    hi0 = 20000
    R = [W_real[j] + [far[j]] * hi0 for j in range(3)]
    lo, hi = 0, hi0
    assert max_splits(R, hi)[0] >= S * S
    while hi - lo > 1:
        n = (hi + lo) // 2
        if max_splits(R, n)[0] < S * S:
            lo = n
        else:
            hi = n
    at_lo = max_splits(R, lo)
    at_hi = max_splits(R, hi)
    results6.append((lo, at_lo, hi, at_hi, diag_synth(W_real, far, at_lo[1]), diag_synth(W_real, far, at_hi[1]), far, rep))
dt6 = time.time() - t0
w6 = min(results6, key=lambda x: (x[0], -x[1][0]))
lo, at_lo, hi, at_hi, synth_lo, synth_hi, far, wrep = w6
lb6 = lo + 1
print(f"\n[2. 6TH-POWER] (2 orbits, {dt6:.2f}s): LB={lb6} (vs 100k: 7439, delta=+{lb6-7439}) | worst={wrep}", flush=True)
print(f"  at_lo={at_lo} | at_hi={at_hi} | far={far}", flush=True)
print(f"  synth at_lo: {synth_lo}", flush=True)
summary['sixth_power'] = {
    'LB': int(lb6),
    'delta_vs_100k': int(lb6 - 7439),
    'configs': 2,
    'time_s': round(dt6, 2),
    'worst_rep': list(wrep),
    'at_lo': [int(at_lo[0]), [int(x) for x in at_lo[1]]],
    'at_hi': [int(at_hi[0]), [int(x) for x in at_hi[1]]],
    'far': [int(x) for x in far],
    'synth_at_lo': synth_lo,
    'synth_at_hi': synth_hi,
}

# 3. 12TH-POWER 6-ANCHOR (1 orbit)
t0 = time.time()
R12 = (0, 3, 0, 9, 0, 0)
X12 = f.safe_cells(True, R12[:5])
P12 = []
for x, y in X12:
    options = [((x + 12 * j) % 144, (y + 24 * j) % 144) for j in range(3)]
    safe = [(u, v) for u, v in options if (u + 26 * v) % 36 != R12[5]]
    P12.extend((u, v, 6 // len(safe)) for u, v in safe)
D12 = sum(w for x, y, w in P12)

@lru_cache(None)
def phases12(t, lock, mod4target, mod4):
    h, a, b = t
    out = [0] * h
    for x, y, w in P12:
        out[(a * x + b * y) % h] += w
    return max((j for i, j in enumerate(out) if (not lock or i % 3 == 0) and i % mod4 == mod4target), default=0)

def mass12(t, c, lock=False, z=0, d=1):
    return -(-(c.numerator * S * phases12(t, lock, z, d)) // (c.denominator * D12))

B12 = [0, 0, 0]
for grp, t, c in tail6:
    B12[grp] = max(B12[grp], mass12(t, c))

W12_real = [[], [], []]
for p, e, grp, u0, c0, locked in R0:
    if p == 37:
        continue
    t = f.profile(p, e)
    u = smaller(t)
    m, i = gcd(p - 1, 4), (p - 1) // e
    v = gcd(m, i)
    if ((p - 1) // 2) % v:
        continue
    d = m // v
    phase = (e // 2 - 2 * t[1]) % d
    W12_real[grp].append(mass12(u, c0 * F(u[0], u0[0]), locked and u[0] % 3 == 0, phase, d))

MX = 20000
A12 = [W12_real[j] + [B12[j]] * MX for j in range(3)]
lo, hi = 0, MX
assert max_splits(A12, hi)[0] >= S * S
while lo + 1 < hi:
    n = (lo + hi) // 2
    if max_splits(A12, n)[0] < S * S:
        lo = n
    else:
        hi = n
at_lo = max_splits(A12, lo)
at_hi = max_splits(A12, hi)
synth_lo = diag_synth(W12_real, B12, at_lo[1])
synth_hi = diag_synth(W12_real, B12, at_hi[1])
dt12 = time.time() - t0
lb12 = lo + 1
print(f"\n[3. 12TH-POWER (twelfth6)] (1 orbit, {dt12:.2f}s): LB={lb12} (vs 100k: 9036, delta=+{lb12-9036})", flush=True)
print(f"  at_lo={at_lo} | at_hi={at_hi} | far={B12}", flush=True)
print(f"  synth at_lo: {synth_lo}", flush=True)
summary['twelfth6'] = {
    'LB': int(lb12),
    'delta_vs_100k': int(lb12 - 9036),
    'configs': 1,
    'time_s': round(dt12, 2),
    'rep': list(R12),
    'at_lo': [int(at_lo[0]), [int(x) for x in at_lo[1]]],
    'at_hi': [int(at_hi[0]), [int(x) for x in at_hi[1]]],
    'far': [int(x) for x in B12],
    'synth_at_lo': synth_lo,
    'synth_at_hi': synth_hi,
}

out_summary = Path('/tmp/wave3/allgroups_highE_summary.json')
out_summary.write_text(json.dumps(summary, indent=2))
print(f"\nALL 3 BENCHMARKS COMPLETE in {time.time()-t_start:.2f}s. Saved {out_summary}", flush=True)
