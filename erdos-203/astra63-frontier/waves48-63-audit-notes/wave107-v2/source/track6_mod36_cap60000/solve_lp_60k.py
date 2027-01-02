import json, time
import numpy as np
from screen_smooth_47 import peel
from verify_mod36_smooth53 import (
    POINTS, allowed, coefficients, evaluate, orbit_representatives
)
from optimize_mod36 import round_weights, solve_orbit_lp

t0 = time.time()
rows = dict(map(int, line.split()) for line in open('order60000_pool.txt'))
d60 = json.load(open('opt_cap60000_mod36.json'))
sub = {p: e for p, e in rows.items() if e <= 60000}
live, rounds = peel(sub)
core = {p: sub[p] for p in sorted(live)}
reps = orbit_representatives(core)
pts_cache = {rep: [i for i in range(len(POINTS)) if allowed(i, rep)] for rep in reps}
anc = {int(q): ps for q, ps in d60['anchors'].items()}
groups = coefficients(core, anc)

weights = []
exact_vals = []
for k, rep in enumerate(reps):
    vk, ck, rk = solve_orbit_lp(groups, rep, pts_cache, None)
    w = round_weights(pts_cache[rep], rk)
    ev = evaluate(groups, rep, w)
    weights.append(w)
    exact_vals.append(ev)
    print(f"orbit {k:2d} {rep}: LP={vk:.12f} EXACT={float(ev):.12f} t={time.time()-t0:.1f}s", flush=True)

worst = max(exact_vals)
wi = exact_vals.index(worst)
print(f"DONE cap=60000 fresh LP: worst={float(worst):.12f} ({worst}) at orbit {wi} escape={float(1-worst):.12f}")
d60['weights'] = weights
d60['worst_exact_num'] = str(worst.numerator)
d60['worst_exact_den'] = str(worst.denominator)
d60['worst_float'] = float(worst)
d60['worst_orbit'] = list(reps[wi])
d60['weights_source'] = 'fresh_highs_lp_cap60000'
json.dump(d60, open('opt_cap60000_freshlp_mod36.json', 'w'), separators=(',', ':'))
print("Saved opt_cap60000_freshlp_mod36.json")
