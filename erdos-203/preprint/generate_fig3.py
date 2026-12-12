#!/usr/bin/env python3
r"""
Generate the hybrid geometry and certificate figure (fig3_hybrid_and_gates.pdf) for Section 3.5-3.6 of the Erdos #203 v9 preprint:
  (a) Punctured F_3^2 \ {(0,0)} geometry for saturated hybrid conditioning (q=3).
  (b) Exact verified v9 certificate upper bounds vs. threshold 1.0.
"""
from fractions import Fraction as F
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch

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

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.95), gridspec_kw={'width_ratios': [0.92, 1.38]})
fig.subplots_adjust(wspace=0.48, left=0.06, right=0.98, top=0.88, bottom=0.22)

# --- Panel (a): Punctured F_3^2 \ {(0,0)} ---
line1 = {(0, 0), (0, 1), (0, 2)}   # k ≡ 0 (mod 3)
line2 = {(0, 0), (1, 1), (2, 2)}   # k - l ≡ 0 (mod 3)

for k in range(3):
    for l in range(3):
        if (k, l) == (0, 0):
            fc, ec, lw = '#fee2e2', '#b91c1c', 1.4
        elif (k, l) in line1:
            fc, ec, lw = '#dbeafe', '#1d4ed8', 1.2
        elif (k, l) in line2:
            fc, ec, lw = '#fef3c7', '#b45309', 1.2
        else:
            fc, ec, lw = '#f8fafc', '#cbd5e1', 0.8
        rect = Rectangle((k - 0.43, l - 0.43), 0.86, 0.86, facecolor=fc, edgecolor=ec, linewidth=lw, zorder=2)
        ax1.add_patch(rect)
        if (k, l) == (0, 0):
            ax1.plot([-0.33, 0.33], [-0.33, 0.33], color='#b91c1c', lw=1.5, zorder=3)
            ax1.plot([-0.33, 0.33], [0.33, -0.33], color='#b91c1c', lw=1.5, zorder=3)
            ax1.text(k, l - 0.28, r'$3\mathbb{Z}^2$', ha='center', va='center', fontsize=7.0,
                     color='#991b1b', fontweight='bold',
                     bbox=dict(boxstyle='round,pad=0.1', fc='white', ec='none', alpha=0.88), zorder=4)
        else:
            ax1.text(k, l, f'({k},{l})', ha='center', va='center', fontsize=8.0, color='#1e293b', zorder=3)

handles = [
    Patch(facecolor='#fee2e2', edgecolor='#b91c1c', label=r'Deleted origin $(0,0)$ ($3\mathbb{Z}^2$)'),
    Patch(facecolor='#dbeafe', edgecolor='#1d4ed8', label=r'Saturated line $k\equiv0$: $2/8 = \frac{3}{4}\cdot\frac{1}{3}$'),
    Patch(facecolor='#fef3c7', edgecolor='#b45309', label=r'Transverse line $k\equiv\ell$: $0$ live overlap'),
]
ax1.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, -0.17),
           ncol=1, fontsize=6.8, frameon=True, edgecolor='#cbd5e1', framealpha=0.96)

ax1.set_xlim(-0.55, 2.55)
ax1.set_ylim(-0.55, 2.55)
ax1.set_xticks([0, 1, 2])
ax1.set_yticks([0, 1, 2])
ax1.set_xlabel(r'$k\,\mathrm{mod}\,3$')
ax1.set_ylabel(r'$\ell\,\mathrm{mod}\,3$')
ax1.set_aspect('equal')
ax1.set_title(r'(a) Punctured $\mathbb{F}_3^2 \setminus \{(0,0)\}$ ($8$ live cells)', fontweight='bold', pad=7)

# --- Panel (b): Exact verified v9 upper bounds vs 1.0 ---
gates = [
    ('Odd index-2 family\n(cube hybrid)',          F(4622618823926511679687, 4723920000000000000000), '#0f766e'),
    ('Noncube: at most\n3 exceptions',          F(35340450446307000671, 35690000000000000000),     '#1d4ed8'),
    ('Odd index-2 family\n(pure/noncube)',       F(201696613694864069, 202500000000000000),         '#1b365d'),
    ('Pure: at most\n3 exceptions',      F(4084538683538884227961, 4100250000000000000000), '#334155'),
    ('Pure/noncube:\nstage-5 witness',            F(84806890917763878598331, 85030560000000000000000), '#7c3aed'),
    ('Cube: at most\n1 outsider',        1 - F(110989350836218198762389743, 173570307591600000000000000000), '#b45309'),
]

assert all(0 < g[1] < 1 for g in gates)
labels = [g[0] for g in gates]
vals = [float(g[1]) for g in gates]
margins = [float(1 - g[1]) for g in gates]
colors = [g[2] for g in gates]
y_pos = np.arange(len(gates))

x_left = 0.972
ax2.barh(y_pos, [v - x_left for v in vals], left=x_left, height=0.56,
         color=colors, alpha=0.88, edgecolor='white', linewidth=0.6, zorder=3)
ax2.axvline(1.0, color='#b91c1c', linestyle='--', linewidth=1.35, label=r'Obstruction gate ($1.0$)', zorder=4)

for y, v, m in zip(y_pos, vals, margins):
    ax2.text(1.0007, y, f'{v:.6f}  ($\\Delta={m:.4f}$)',
             va='center', ha='left', fontsize=6.9, color='#1e293b')

ax2.set_yticks(y_pos)
ax2.set_yticklabels(labels, fontsize=7.6)
ax2.set_xlim(x_left, 1.0168)
ax2.set_xticks([0.975, 0.985, 0.995, 1.000])
ax2.set_xlabel(r'Upper bound, rounded for display (near $1.0$)')
ax2.set_title(r'(b) Upper bounds from six certificates', fontweight='bold', pad=7)
ax2.grid(True, axis='x', linestyle=':', color='#cbd5e1', linewidth=0.6, zorder=0)
ax2.legend(loc='upper center', bbox_to_anchor=(0.45, -0.17),
           ncol=1, fontsize=6.9, frameon=True, edgecolor='#cbd5e1', framealpha=0.96)

fig.savefig('fig3_hybrid_and_gates.pdf', bbox_inches='tight')
fig.savefig('fig3_hybrid_and_gates.png', dpi=220, bbox_inches='tight')
plt.close(fig)
print("Figure 3 regenerated cleanly.")
