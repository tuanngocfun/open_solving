#!/usr/bin/env python3
"""
Generate Figure 1 (fig1_transverse_intersection.pdf) for the Erdős #203 preprint.
Independently verifies that all 13 {2,3}-primes are full-order (e_p = p - 1),
that all 12 spanning-tree edges are transverse at r in {2, 3} whenever both divide
the endpoints' orders, and that the exact rational Hunter-Worsley bound equals
3367379/5038848 - 1992467/20155392 = 3825683/6718464.
"""
from fractions import Fraction
from math import gcd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as patches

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

def mult_order(a: int, p: int) -> int:
    d = p - 1
    n = d
    facs = []
    f = 2
    while f * f <= n:
        while n % f == 0:
            facs.append(f)
            n //= f
        f += 1
    if n > 1:
        facs.append(f if n == f else n)
    for fac in facs:
        if pow(a, d // fac, p) == 1:
            d //= fac
    return d

def joint_order(p: int) -> int:
    o2 = mult_order(2, p)
    o3 = mult_order(3, p)
    return o2 * o3 // gcd(o2, o3)

def direction_mod_r(p: int, r: int):
    """Return projective slope [u : v] in P^1(F_r) for 2^k 3^l = 1 mod p, or None if r nmid e_p."""
    ep = joint_order(p)
    if ep % r != 0:
        return None
    # Find generator g of H_p = <2,3> in F_p^* (since full-order, primitive root mod p)
    g = 2
    while mult_order(g, p) != ep:
        g += 1
    # Discrete logs mod r: 2 = g^a, 3 = g^b
    a = next(x for x in range(ep) if pow(g, x, p) == 2 % p) % r
    b = next(x for x in range(ep) if pow(g, x, p) == 3 % p) % r
    if a != 0:
        inv_a = pow(a, -1, r)
        return (1, (b * inv_a) % r)
    return (0, 1)

# Verified 13 full-order {2,3}-primes and maximum-weight transverse spanning tree
PRIMES = [5, 7, 13, 17, 19, 37, 109, 163, 257, 487, 1459, 2917, 39367]
EDGES = [
    (5, 7), (5, 13), (5, 17), (7, 19), (5, 37), (5, 109),
    (5, 257), (13, 163), (5, 487), (7, 1459), (5, 2917), (5, 39367)
]

orders = {p: joint_order(p) for p in PRIMES}
for p, ep in orders.items():
    assert ep == p - 1, f"Prime {p} is NOT full-order: e_p={ep}"

for u, v in EDGES:
    for r in (2, 3):
        du = direction_mod_r(u, r)
        dv = direction_mod_r(v, r)
        if du is not None and dv is not None:
            assert du != dv, f"Edge ({u},{v}) is NOT transverse mod {r}: {du} == {dv}"

raw_mass = sum(Fraction(1, orders[p]) for p in PRIMES)
saving = sum(Fraction(1, orders[u] * orders[v]) for u, v in EDGES)
net_bound = raw_mass - saving
assert raw_mass == Fraction(3367379, 5038848)
assert saving == Fraction(1992467, 20155392)
assert net_bound == Fraction(3825683, 6718464)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.85), gridspec_kw={'width_ratios': [0.95, 1.35]})
fig.subplots_adjust(wspace=0.22, left=0.06, right=0.98, top=0.88, bottom=0.13)

# Panel (a): Transverse vs Parallel on F_5^2
grid_x, grid_y = np.meshgrid(np.arange(5), np.arange(5))
ax1.scatter(grid_x, grid_y, s=36, color='#d9dee3', edgecolor='#8a96a3', linewidth=0.6, zorder=1)

pts1 = [(k, (1 - k) % 5) for k in range(5)]
pts2 = [(k, (3 * (3 - k)) % 5) for k in range(5)]
pts3 = [(k, (3 - k) % 5) for k in range(5)]

ax1.scatter([p[0] for p in pts1], [p[1] for p in pts1], s=75, color='#1b365d', marker='o',
            label=r'$L_1: k+\ell \equiv 1\ (\mathrm{mod}\ 5)$', zorder=3)
ax1.scatter([p[0] for p in pts2], [p[1] for p in pts2], s=75, color='#b83a2d', marker='s',
            label=r'$L_2: k+2\ell \equiv 3\ (\mathrm{mod}\ 5)$', zorder=3)
ax1.scatter([p[0] for p in pts3], [p[1] for p in pts3], s=55, facecolor='none', edgecolor='#1b365d',
            linewidth=1.5, linestyle='--', marker='o',
            label=r'$L_3 \parallel L_1: k+\ell \equiv 3$', zorder=3)

for ix, iy in set(pts1) & set(pts2):
    ax1.scatter([ix], [iy], s=200, facecolor='none', edgecolor='#d97706', linewidth=2.2, zorder=4)
    ax1.annotate(r'Unique hit' + '\n' + r'$\mu = 1/5^2$',
                 xy=(ix, iy), xytext=(ix - 2.35, iy + 0.85),
                 fontsize=7.6, color='#9a3412', fontweight='bold',
                 bbox=dict(boxstyle='round,pad=0.2', fc='#fffbeb', ec='#d97706', lw=0.8),
                 arrowprops=dict(arrowstyle='->', color='#d97706', lw=1.2, connectionstyle='arc3,rad=-0.15'),
                 zorder=5)

ax1.set_xlim(-0.55, 4.65)
ax1.set_ylim(-0.55, 4.85)
ax1.set_xticks(range(5))
ax1.set_yticks(range(5))
ax1.set_xlabel(r'$k \ \mathrm{mod}\ 5$')
ax1.set_ylabel(r'$\ell \ \mathrm{mod}\ 5$')
ax1.set_title(r'(a) Transverse vs. parallel lines on $\mathbb{F}_5^2$', fontweight='bold', pad=7)
ax1.grid(True, linestyle=':', color='#cbd5e1', linewidth=0.6, zorder=0)
ax1.legend(loc='upper left', fontsize=6.6, frameon=True, framealpha=0.95, edgecolor='#cbd5e1', borderpad=0.35)
ax1.set_aspect('equal')

# Panel (b): Verified 13-prime spanning tree (hub 5, secondary hubs 7 and 13)
ax2.axis('off')
ax2.set_xlim(-0.4, 11.4)
ax2.set_ylim(-0.65, 6.45)
ax2.set_title(r'(b) Verified $\{2,3\}$-base spanning tree ($13$ full-order primes)', fontweight='bold', pad=7)

# Clean hierarchical layout centered on root 5 (degree 9), with branches 7 -> {19, 1459} and 13 -> {163}
nodes = [
    # Top row: main hub 5, plus hubs 7 and 13
    (5,     5.0, 5.25, '#1b365d', 'above'),
    (7,     9.0, 5.25, '#1b365d', 'above'),
    (13,    1.2, 5.25, '#1b365d', 'above'),
    # Middle row: 4 leaves of 5 on center-left/center, plus children of 13 and 7
    (163,   1.2, 3.05, '#2b5c8f', 'below'),
    (17,    2.7, 3.05, '#2b5c8f', 'below'),
    (37,    4.2, 3.05, '#2b5c8f', 'below'),
    (109,   5.7, 3.05, '#2b5c8f', 'below'),
    (257,   7.2, 3.05, '#2b5c8f', 'below'),
    (19,    8.8, 3.05, '#2b5c8f', 'below'),
    (1459, 10.4, 3.05, '#4f7cac', 'below'),
    # Bottom row: remaining 3 leaves of 5 (487, 2917, 39367) with clean fanned edges
    (487,   2.8, 1.05, '#4f7cac', 'below'),
    (2917,  5.5, 1.05, '#4f7cac', 'below'),
    (39367, 8.2, 1.05, '#64748b', 'below'),
]
pos = {p: (x, y) for p, x, y, _, _ in nodes}

# Draw edges (slightly curved for the 3 long edges from 5 to bottom row so they don't pass behind middle circles)
long_edges = {(5, 487), (5, 2917), (5, 39367)}
for u, v in EDGES:
    x1, y1 = pos[u]
    x2, y2 = pos[v]
    if (u, v) in long_edges:
        # Plot gently curved arc via Bezier or annotate arrow
        rad = 0.22 if v == 487 else (-0.22 if v == 39367 else 0.08)
        ax2.annotate('', xy=(x2, y2), xytext=(x1, y1),
                     arrowprops=dict(arrowstyle='-', color='#94a3b8', lw=1.25,
                                     connectionstyle=f'arc3,rad={rad}'),
                     zorder=1)
    else:
        ax2.plot([x1, x2], [y1, y2], color='#94a3b8', linewidth=1.35, zorder=1)

for p, x, y, col, lpos in nodes:
    rad = 0.56 if p >= 10000 else (0.50 if p >= 1000 else 0.45)
    ax2.add_patch(patches.Circle((x, y), radius=rad, facecolor=col, edgecolor='white', linewidth=1.3, zorder=3))
    fsize = 5.5 if p >= 10000 else (6.1 if p >= 1000 else (6.7 if p >= 100 else 7.5))
    ax2.text(x, y, str(p), color='white', ha='center', va='center', fontsize=fsize, fontweight='bold', zorder=4)
    ly = y + rad + 0.24 if lpos == 'above' else y - rad - 0.25
    ax2.text(x, ly, f'$e={orders[p]}$', color='#334155', ha='center', va='center', fontsize=6.1,
             bbox=dict(boxstyle='round,pad=0.07', fc='white', ec='none', alpha=0.92), zorder=6)

ax2.text(5.5, -0.35,
         r'Raw $\frac{3367379}{5038848} - $ Tree $\frac{1992467}{20155392} = \frac{3825683}{6718464} \approx 0.569428$',
         ha='center', va='center', fontsize=7.6, color='#1b365d',
         bbox=dict(boxstyle='round,pad=0.28', fc='#f1f5f9', ec='#94a3b8', lw=0.75), zorder=7)

fig.savefig('fig1_transverse_intersection.pdf', bbox_inches='tight')
fig.savefig('fig1_transverse_intersection.png', dpi=220, bbox_inches='tight')
plt.close(fig)
print("Figure 1 generated and verified cleanly.")
