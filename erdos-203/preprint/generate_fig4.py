#!/usr/bin/env python3
"""
Generate Figure 4 (fig4_cube40_and_stage7.pdf) for Section 3.6 / Appendix C of the Erdos #203 v9 preprint:
  (a) Exact weights of all 222 even-order index-2 primes (n <= 1024) vs. envelope 1/(16 n^{3/4}) and top-39 cutoff.
  (b) Finite noncube index-2 stage diagnostic (stages 5, 7, and 11..499) vs. old noncube slack.
"""
from fractions import Fraction as F
from math import isqrt, prod
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({
    'font.family': 'serif',
    'font.serif': ['DejaVu Serif', 'Times New Roman', 'Computer Modern Roman'],
    'mathtext.fontset': 'cm',
    'axes.linewidth': 0.8,
    'xtick.labelsize': 8,
    'ytick.labelsize': 8,
    'axes.labelsize': 9,
    'axes.titlesize': 9.5,
})

# Load exact schedule from data/schedule.tsv
sch = {}
with open('data/schedule.tsv') as f:
    for line in f:
        parts = line.strip().split()
        if len(parts) >= 2 and parts[0].isdigit():
            sch[int(parts[0])] = int(parts[1])

cap = {q: F(100, 100 - d) for q, d in sch.items()}
for q in (7, 11, 23):
    cap[q] *= F(q, q - 1)

def is_prime(n):
    return n > 1 and all(n % i for i in range(2, isqrt(n) + 1))

def powers(n):
    v = {}
    for r in range(2, isqrt(n) + 1):
        if n % r == 0:
            v[r] = 1
            while n % r == 0:
                n //= r
                v[r] *= r
    if n > 1:
        v[n] = n
    return v

def exact(p, e, v):
    return (is_prime(p) and all(pow(g, e, p) == 1 for g in (2, 3))
            and all(any(pow(g, e // r, p) != 1 for g in (2, 3)) for r in v))

def slope2(p, e):
    a, b = pow(2, e // 2, p), pow(3, e // 2, p)
    return 2 if a == 1 else next(i for i in range(2) if pow(a, i, p) == b)

rows = []
for n in range(1, 1025):
    e, p = 12 * n, 24 * n + 1
    v = powers(e)
    if not exact(p, e, v):
        continue
    t2 = F(15, 16) if slope2(p, e) == 1 else F(3, 4)
    w = F(1, 16 * n) * prod(cap.get(r, F(10, 7)) for r in v if r >= 5) * t2
    rows.append((w, n, p))

assert len(rows) == 222
rows_sorted = sorted(rows, reverse=True)
cut_w = rows_sorted[38][0]
assert cut_w == F(25, 41472)
top39_set = {p for _, _, p in rows_sorted[:39]}
top39_sum = sum(w for w, _, _ in rows_sorted[:39])
budget = F(439249602288969640313, 4723920000000000000000)
assert top39_sum < F(927, 10000) < F(929, 10000) < budget
assert 16**4 * 1025**3 * cut_w**4 > 1

ns_top = [n for w, n, p in rows if p in top39_set]
ws_top = [float(w) for w, n, p in rows if p in top39_set]
ns_rest = [n for w, n, p in rows if p not in top39_set]
ws_rest = [float(w) for w, n, p in rows if p not in top39_set]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), gridspec_kw={'width_ratios': [1.22, 1.0]})
fig.subplots_adjust(wspace=0.32, left=0.07, right=0.97, top=0.86, bottom=0.15)

# --- Panel (a): Cube >= 40 scatter + envelope ---
n_grid = np.logspace(0, 3.25, 300)
env = 1.0 / (16.0 * (n_grid ** 0.75))

ax1.scatter(ns_rest, ws_rest, s=13, color='#94a3b8', alpha=0.72, edgecolors='none',
            label='Other $183$ eligible primes ($n \\leq 1024$)', zorder=2)
ax1.scatter(ns_top, ws_top, s=22, color='#1b365d', alpha=0.92, edgecolors='white', linewidths=0.35,
            label=f'Top $39$ weights (sum $\\approx {float(top39_sum):.4f} < 0.0929$)', zorder=4)
ax1.plot(n_grid, env, color='#b91c1c', linewidth=1.55, label=r'Exact envelope $1/(16\,n^{3/4})$', zorder=3)
ax1.axhline(float(cut_w), color='#d97706', linestyle='--', linewidth=1.2,
            label=r'39th weight $= 25/41472 \approx 6.03\times10^{-4}$', zorder=3)
ax1.axvline(1025, color='#475569', linestyle='-.', linewidth=0.95, zorder=2)

ax1.text(1025 * 0.88, 0.025, r'$n=1025$' + '\n' + r'(first unenumerated $n$)', ha='right', va='top',
         fontsize=6.8, color='#1e293b',
         bbox=dict(boxstyle='round,pad=0.18', fc='white', ec='#94a3b8', alpha=0.94, lw=0.6), zorder=5)

# Annotate top 3 primes cleanly in open white space below the envelope
annot_pos = {
    73:  (2.85, 0.0068),
    97:  (4.45, 0.0052),
    241: (10.5, 0.0033),
}
for w_val, n_val, p_val in rows_sorted[:3]:
    tx, ty = annot_pos[p_val]
    ax1.annotate(f'$p={p_val}$', xy=(n_val, float(w_val)),
                 xytext=(tx, ty), ha='center', va='top',
                 fontsize=6.8, color='#1e293b',
                 arrowprops=dict(arrowstyle='-', color='#64748b', lw=0.65))

ax1.set_xscale('log')
ax1.set_yscale('log')
ax1.set_xlim(1.8, 1900)
ax1.set_ylim(5e-5, 0.045)
ax1.set_xlabel(r'Reduced order $n = e_p / 12$ (log scale)')
ax1.set_ylabel(r'Punctured cube marginal cap $W(n)$')
ax1.set_title(r'(a) Cube $\geq 40$ census ($222$ rows) & tail cutoff', fontweight='bold', pad=7)
ax1.grid(True, which='major', linestyle=':', color='#cbd5e1', linewidth=0.6, zorder=0)
ax1.legend(loc='lower left', fontsize=6.4, frameon=True, framealpha=0.96, edgecolor='#cbd5e1')

# --- Panel (b): Noncube index-2 finite diagnostic (stages 5, 7, 11..499) ---
# Rounded display values from stages-five-seven/README.md; separate local comparisons, not a joint certificate.
cats = [r'$q=5$', r'$q=7$', r'$11 \leq q \leq 499$']
before_vals = [0.015328248474, 0.021899336345, 0.063565663282 - 0.015328248474 - 0.021899336345]
after_vals  = [0.012017097975, 0.015987345497, 0.063565663282 - 0.015328248474 - 0.021899336345]
old_slack = 1.0 - float(F(201696613694864069, 202500000000000000))

x = np.arange(len(cats))
w_bar = 0.34
b1 = ax2.bar(x - w_bar/2, before_vals, width=w_bar, color='#94a3b8', edgecolor='white',
             label='Baseline finite increment', zorder=3)
b2 = ax2.bar(x + w_bar/2, after_vals, width=w_bar, color='#1b365d', edgecolor='white',
             label='Separate local refinements', zorder=3)

ax2.axhline(old_slack, color='#b91c1c', linestyle='--', linewidth=1.3,
            label=rf'Old noncube slack $\approx {old_slack:.4f}$', zorder=4)

ax2.text(0 + w_bar/2, after_vals[0] + 0.0007, '$-21.6\\%$', ha='center', va='bottom', fontsize=6.8, color='#1b365d', fontweight='bold')
ax2.text(1 + w_bar/2, after_vals[1] + 0.0007, '$-27.0\\%$', ha='center', va='bottom', fontsize=6.8, color='#1b365d', fontweight='bold')
ax2.text(2 + w_bar/2, after_vals[2] + 0.0007, 'unchanged', ha='center', va='bottom', fontsize=6.5, color='#475569')

ax2.set_xticks(x)
ax2.set_xticklabels(cats, fontsize=8.0)
ax2.set_ylabel(r'Added finite noncube pair charge')
ax2.set_ylim(0, 0.0325)
ax2.set_title(r'(b) Noncube index-$2$ finite diagnostic ($58.6\%$ at $5,7$)', fontweight='bold', pad=7)
ax2.grid(True, axis='y', linestyle=':', color='#cbd5e1', linewidth=0.6, zorder=0)
ax2.legend(loc='upper left', fontsize=6.5, frameon=True, framealpha=0.96, edgecolor='#cbd5e1')

fig.savefig('fig4_cube40_and_stage7.pdf', bbox_inches='tight')
fig.savefig('fig4_cube40_and_stage7.png', dpi=220, bbox_inches='tight')
plt.close(fig)
print("Figure 4 generated cleanly.")
