"""
Demonstrate why some units are excluded from momentum imaging.
Shows: (good unit) C2+=C2, N+=N1 gives clean Newton plot
       (bad unit) C2+=C2 vs C2+=C3 mixed gives blurred Newton plot
"""
import numpy as np
import matplotlib.pyplot as plt
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from simulate import build_pyrimidine, run_all_configs, compute_newton_plot, angle_between

# Reuse the simulation from simulate.py
pos_A, masses_amu, types, labels = build_pyrimidine()
bohr_per_angstrom = 1.0 / 0.529177

results = run_all_configs()
labels_arr = np.array(labels)

# ============================================================
# Good unit: C2+ = C2, N+ = N3  (only one C2+ source)
# All events with C2+(C2) + N+(N3) - clean single orientation
# ============================================================
mom_good, lbl_good, typ_good = compute_newton_plot(results, 1)  # C2+ = C2

# ============================================================
# Bad unit: mix of C2+ = C2 + N=N3  AND  C2+ = C4 + N=N1  
# These two orientations produce DIFFERENT Newton plots
# ============================================================
mom_c2, lbl_c2, typ_c2 = compute_newton_plot(results, 1)  # C2+ = C2
mom_c4, lbl_c4, typ_c4 = compute_newton_plot(results, 3)  # C2+ = C4

# Build a blended Newton plot (average of both orientations)
# In reality, events from both would be mixed, creating two overlapping images
mom_blended = np.zeros_like(mom_c2)
# Just use C2 orientation for heavy atoms + overlay C4 orientation

# ============================================================
# Plot
# ============================================================
fig, axes = plt.subplots(1, 3, figsize=(18, 5.5))

C_BLACK, C_RED, C_BLUE, C_GRAY = '#222', '#C33', '#36C', '#AAA'

titles = [
    '(a) Good unit: C²⁺=C2 only\nsingle molecular orientation',
    '(b) Overlay of TWO orientations\nC²⁺=C2 and C²⁺=C4 mixed',
    '(c) Bad unit effect\nsame atom appears in TWO places'
]

for ax_idx, (ax, title) in enumerate(zip(axes, titles)):
    ax.axhline(0, color=C_GRAY, lw=0.5, ls='--')
    ax.axvline(0, color=C_GRAY, lw=0.5, ls='--')
    ax.set_xlabel('px (a.u.)')
    ax.set_ylabel('py (a.u.)')
    ax.set_title(title, fontsize=11, loc='left', fontweight='bold')
    ax.set_aspect('equal')

# Panel (a): Clean - only C2+ = C2
ax = axes[0]
for i in range(10):
    px, py = mom_good[i, 0], mom_good[i, 1]
    if typ_good[i] == 0:
        ax.scatter(px, py, c=C_RED, marker='s', s=100, zorder=5, edgecolors='white')
        ax.annotate(lbl_good[i], (px, py), fontsize=9, fontweight='bold', color=C_RED,
                    textcoords="offset points", xytext=(5, 5))
    elif typ_good[i] == 1:
        ax.scatter(px, py, c=C_BLACK, marker='o', s=100, zorder=5, edgecolors='white')
        ax.annotate(lbl_good[i], (px, py), fontsize=9, fontweight='bold', color=C_BLACK,
                    textcoords="offset points", xytext=(5, 5))
    else:
        ax.scatter(px, py, c=C_BLUE, marker='^', s=60, zorder=4, alpha=0.5)
ax.text(0.02, 0.98, 'All atoms at UNIQUE positions', transform=ax.transAxes,
        fontsize=10, va='top', color='#393',
        bbox=dict(boxstyle='round', facecolor='lightgreen', alpha=0.4))

# Panel (b): Overlay of BOTH orientations
ax = axes[1]
# Draw C2+ = C2 orientation (faded)
for i in range(10):
    px, py = mom_c2[i, 0], mom_c2[i, 1]
    if typ_c2[i] == 0:
        ax.scatter(px, py, c=C_RED, marker='s', s=60, zorder=3, alpha=0.4, edgecolors='none')
    elif typ_c2[i] == 1:
        ax.scatter(px, py, c=C_BLACK, marker='o', s=60, zorder=3, alpha=0.4, edgecolors='none')
        if i != 1:  # not the C2+ itself
            ax.annotate(f'{lbl_c2[i]}\n(C2 frame)', (px, py), fontsize=6, alpha=0.4,
                        textcoords="offset points", xytext=(3, 3))
    else:
        ax.scatter(px, py, c=C_BLUE, marker='^', s=40, zorder=2, alpha=0.3)

# Draw C2+ = C4 orientation (faded, different color scheme)
for i in range(10):
    px, py = mom_c4[i, 0], mom_c4[i, 1]
    if typ_c4[i] == 0:
        ax.scatter(px, py, c='orange', marker='s', s=60, zorder=3, alpha=0.4, edgecolors='none')
    elif typ_c4[i] == 1:
        ax.scatter(px, py, c='dimgray', marker='o', s=60, zorder=3, alpha=0.4, edgecolors='none')
        if i != 3:
            ax.annotate(f'{lbl_c4[i]}\n(C4 frame)', (px, py), fontsize=6, alpha=0.4, color='dimgray',
                        textcoords="offset points", xytext=(3, 3))
    else:
        ax.scatter(px, py, c='cyan', marker='^', s=40, zorder=2, alpha=0.3)

ax.text(0.02, 0.98, 'SAME atom (e.g. C5) appears\nat DIFFERENT positions', transform=ax.transAxes,
        fontsize=10, va='top', color='red',
        bbox=dict(boxstyle='round', facecolor='lightcoral', alpha=0.4))

# Panel (c): The "bad unit effect" — same atom in two positions
ax = axes[2]
# Draw the positions that would be seen in a combined analysis
# C2 frame: label atoms
# C4 frame: same atoms but at different positions → ambiguity
for i in range(10):
    px1, py1 = mom_c2[i, 0], mom_c2[i, 1]
    px2, py2 = mom_c4[i, 0], mom_c4[i, 1]
    
    if typ_c2[i] == 1 and i != 1 and i != 3:  # C atoms (not the C2+)
        ax.plot([px1, px2], [py1, py2], 'r--', lw=0.8, alpha=0.5)
        ax.scatter(px1, py1, c=C_BLACK, marker='o', s=80, zorder=5, edgecolors='white')
        ax.scatter(px2, py2, c=C_BLACK, marker='o', s=80, zorder=5, edgecolors='white')
        ax.annotate(f'{lbl_c2[i]}?', (px1, py1), fontsize=9, fontweight='bold', color=C_BLACK,
                    textcoords="offset points", xytext=(5, 5))
        ax.annotate(f'{lbl_c2[i]}?', (px2, py2), fontsize=9, fontweight='bold',
                    textcoords="offset points", xytext=(5, 5))
    
    if typ_c2[i] == 0:
        ax.plot([px1, px2], [py1, py2], 'r--', lw=0.8, alpha=0.5)
        ax.scatter(px1, py1, c=C_RED, marker='s', s=80, zorder=5, edgecolors='white')
        ax.scatter(px2, py2, c=C_RED, marker='s', s=80, zorder=5, edgecolors='white')

ax.text(0.5, 0.98, 'red dashed = same atom, two positions\n→ UNIT EXCLUDED', transform=ax.transAxes,
        fontsize=10, va='top', ha='center', color='darkred', fontweight='bold',
        bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.6))

plt.tight_layout()
plt.savefig('/home/asice-cloud/projects/air/sim/good_vs_bad_unit.pdf', dpi=150, bbox_inches='tight')
plt.savefig('/home/asice-cloud/projects/air/sim/good_vs_bad_unit.png', dpi=150, bbox_inches='tight')
print("Saved to sim/good_vs_bad_unit.*")

# ============================================================
# Key insight: why does unit 9 have mixed C2+ but unit 6 doesn't?
# ============================================================
print("\n" + "="*60)
print("WHY UNIT 6 IS GOOD, UNIT 9 IS BAD (pyrimidine)")
print("="*60)
print("""
Unit 6 (good):
  C²⁺ comes from C₂ only (or symmetry-equivalent C₆)
  → All events share the same molecular frame
  → Clean Newton plot ✓

Unit 9 (bad):  
  C²⁺ can come from C₂ OR C₄ (NONEQUIVALENT positions)
  → Half the events aligned with C₂ as x-axis
  → Other half aligned with C₄ as x-axis
  → The two orientations are NOT the same
  → Newton plot is a superposition → excluded ✗

The check:
  B section draws Newton plots for ALL units
  Units where C²⁺/N⁺ correspond to only ONE molecular 
  orientation → red border → CANDIDATE
  Units mixing DIFFERENT orientations → no red border → EXCLUDED
""")
