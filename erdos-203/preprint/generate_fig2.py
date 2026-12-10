#!/usr/bin/env python3
"""
Generate Figure 2 (fig2_stage_charges.pdf) for Appendix A of the Erdős #203 preprint
directly from the exact integer audit log (data/delete_23_47_71.log) and schedule (data/schedule.tsv).
"""
import os, re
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

log_path = os.path.join('data', 'delete_23_47_71.log')
sched_path = os.path.join('data', 'schedule.tsv')

delta_map = {}
with open(sched_path) as f:
    for line in f:
        parts = line.strip().split()
        if len(parts) >= 2 and parts[0].isdigit():
            delta_map[int(parts[0])] = float(parts[1]) / 100.0

SCALE = 1e16
qs, known_hi, cross_hi, both_hi, head_hi = [], [], [], [], []
with open(log_path) as f:
    for line in f:
        m = re.match(
            r'^q\s+(\d+)\s+known\s+\[\d+,(\d+)\]\s+cross\s+\[\d+,(\d+)\]\s+both\s+\[\d+,(\d+)\]\s+head\s+\[\d+,(\d+)\]',
            line.strip()
        )
        if m:
            qs.append(int(m.group(1)))
            known_hi.append(int(m.group(2)) / SCALE)
            cross_hi.append(int(m.group(3)) / SCALE)
            both_hi.append(int(m.group(4)) / SCALE)
            head_hi.append(int(m.group(5)) / SCALE)

qs = np.array(qs)
known_hi = np.array(known_hi)
cross_hi = np.array(cross_hi)
head_hi = np.array(head_hi)
dheads = np.diff(np.concatenate([[0.0], head_hi]))

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.65), gridspec_kw={'width_ratios': [1.15, 1.0]})
fig.subplots_adjust(wspace=0.33, left=0.07, right=0.93, top=0.87, bottom=0.15)

ax1.fill_between(qs, 0, known_hi, color='#dbeafe', alpha=0.85, label='Known\u2013known 2D table $D(A,A)$', zorder=1)
ax1.fill_between(qs, known_hi, known_hi + cross_hi, color='#fde68a', alpha=0.85, label=r'Mixed complement $2D(A,R)$', zorder=2)
ax1.fill_between(qs, known_hi + cross_hi, head_hi, color='#fecaca', alpha=0.85, label=r'Analytic wheel $D(R,R)$', zorder=3)
ax1.plot(qs, head_hi, color='#1b365d', linewidth=1.8, label=r'Total cumulative stage charge ($q \leq 997$)', zorder=4)

rem_budget = 1.0 - 0.569444984779096
ax1.axhline(rem_budget, color='#b83a2d', linestyle='--', linewidth=1.3,
            label=rf'Remaining budget $1 - B_{{2,3}} \approx {rem_budget:.3f}$', zorder=5)
ax1.axvline(127, color='#475569', linestyle='-.', linewidth=0.9, zorder=4)
ax1.axvline(499, color='#475569', linestyle='-.', linewidth=0.9, zorder=4)

ax1.text(127 * 0.88, 0.415, r'$q=127$' + '\n' + r'(16M$\to$4M)', ha='right', va='top', fontsize=6.6,
         color='#1e293b', bbox=dict(boxstyle='round,pad=0.16', fc='white', ec='#94a3b8', alpha=0.94, lw=0.6), zorder=6)
ax1.text(499 * 0.88, 0.415, r'$q=499$' + '\n' + r'(analytic)', ha='right', va='top', fontsize=6.6,
         color='#1e293b', bbox=dict(boxstyle='round,pad=0.16', fc='white', ec='#94a3b8', alpha=0.94, lw=0.6), zorder=6)

ax1.set_xscale('log')
ax1.set_xlim(4.5, 1150)
ax1.set_ylim(0.0, 0.49)
ax1.set_xlabel(r'Largest prime factor $q$ (log scale)')
ax1.set_ylabel(r'Cumulative stage charge')
ax1.set_title(r'(a) Cumulative mod-$840$ stage charges ($q \leq 997$)', fontweight='bold', pad=7)
ax1.grid(True, which='major', linestyle=':', color='#cbd5e1', linewidth=0.6, zorder=0)
ax1.legend(loc='lower right', fontsize=6.3, frameon=True, framealpha=0.96, edgecolor='#cbd5e1')

n_show = 7
q_top = qs[:n_show]
dh_top = dheads[:n_show]
dl_top = [delta_map[int(q)] for q in q_top]
x_idx = np.arange(n_show)

ax2.bar(x_idx, dh_top, width=0.58, color='#1b365d', edgecolor='white', linewidth=0.5,
        label=r'Stage charge $\Delta\,\mathrm{head}(q)$', zorder=3)
ax2.set_xticks(x_idx)
ax2.set_xticklabels([str(q) for q in q_top])
ax2.set_xlabel(r'First $7$ odd prime stages ($q \leq 23$: $64.2\%$ of head charge)')
ax2.set_ylabel(r'Per-stage charge $\Delta\,\mathrm{head}(q)$', color='#1b365d')
ax2.tick_params(axis='y', labelcolor='#1b365d')
ax2.set_ylim(0, max(dh_top) * 1.24)
ax2.grid(True, axis='y', linestyle=':', color='#cbd5e1', linewidth=0.6, zorder=0)

ax2r = ax2.twinx()
ax2r.plot(x_idx, dl_top, color='#d97706', marker='o', markersize=4.8, linewidth=1.6,
          label=r'Truncation threshold $\delta_q$', zorder=4)
ax2r.set_ylabel(r'Threshold $\delta_q$', color='#b45309')
ax2r.tick_params(axis='y', labelcolor='#b45309')
ax2r.set_ylim(0.0, 0.26)

ax2.set_title(r'(b) Early stage concentration & $\delta_q$ schedule', fontweight='bold', pad=7)
h1, l1 = ax2.get_legend_handles_labels()
h2, l2 = ax2r.get_legend_handles_labels()
ax2.legend(h1 + h2, l1 + l2, loc='upper right', fontsize=6.6, frameon=True, framealpha=0.96, edgecolor='#cbd5e1')

fig.savefig('fig2_stage_charges.pdf', bbox_inches='tight')
fig.savefig('fig2_stage_charges.png', dpi=220, bbox_inches='tight')
plt.close(fig)
print("Figure 2 generated cleanly from data/delete_23_47_71.log and data/schedule.tsv.")
