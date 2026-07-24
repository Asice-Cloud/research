"""
PC Coulomb explosion simulation for pyrimidine (C4H4N2)
========================================================
Simple point-charge model: all atoms charged instantaneously,
then evolve under mutual Coulomb repulsion.

Based on: Phys. Rev. Lett. 133, 193002 (2024)
"""

import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import matplotlib

matplotlib.rcParams.update({'font.size': 11})
plt.rcParams['axes.unicode_minus'] = False

# ============================================================
# 1. Molecular geometry — pyrimidine (approximate, in Angstrom)
# ============================================================
# Ring numbering:  N1--C2--N3--C4--C5--C6-- (around the ring)
# H atoms attached to C2, C4, C5, C6 (radially outward)
#
# Approximate bond lengths: C-C ~1.39 Å, C-N ~1.34 Å, C-H ~1.09 Å
# Construct a rough hexagon

def build_pyrimidine():
    """
    Build realistic pyrimidine geometry using internal coordinates.
    Ring: N1--C2--N3--C4--C5--C6-- (around ring)
    H attached to each C (positions 2,4,5,6), none on N.

    Reference bond lengths (Å) and angles (deg) from NIST CCCBDB:
      C-N ≈ 1.338, C-C ≈ 1.393, C-H ≈ 1.087
      Angles at N ≈ 116°, at C between two N ≈ 126°, others ≈ 122°/117°
    """
    n_atoms = 10
    labels = ['N1', 'C2', 'N3', 'C4', 'C5', 'C6', 'H2', 'H4', 'H5', 'H6']

    # Bond lengths
    d_CN = 1.338   # C-N
    d_CC = 1.393   # C-C
    d_CH = 1.087   # C-H

    # Build ring using internal coordinates, starting from N1 at origin
    pos_ring = np.zeros((6, 2))

    # N1 at origin
    pos_ring[0] = [0.0, 0.0]

    # C6: place along +x at C-N distance
    pos_ring[5] = [d_CN, 0.0]

    # C2: from N1, at angle ∠C6-N1-C2 ≈ 116°
    ang_N = np.deg2rad(116.0)
    pos_ring[1] = [d_CN * np.cos(ang_N), d_CN * np.sin(ang_N)]

    # N3: from C2, C2-N3 distance, angle ∠N1-C2-N3 ≈ 126°
    # C2-N1 direction is back to N1. C2-N3 makes angle 126° from C2-N1.
    v_c2_n1 = pos_ring[0] - pos_ring[1]  # from C2 to N1
    ang_c2 = np.deg2rad(126.0)
    cos_a, sin_a = np.cos(ang_c2), np.sin(ang_c2)
    # Rotate v_c2_n1 by +ang_c2
    direction = np.array([
        cos_a * v_c2_n1[0] - sin_a * v_c2_n1[1],
        sin_a * v_c2_n1[0] + cos_a * v_c2_n1[1]
    ])
    direction = direction / np.linalg.norm(direction)
    pos_ring[2] = pos_ring[1] + d_CN * direction

    # C4: from N3, N3-C4 distance, angle ∠C2-N3-C4 ≈ 116°
    v_n3_c2 = pos_ring[1] - pos_ring[2]
    ang_n3 = np.deg2rad(116.0)
    cos_a, sin_a = np.cos(ang_n3), np.sin(ang_n3)
    direction = np.array([
        cos_a * v_n3_c2[0] - sin_a * v_n3_c2[1],
        sin_a * v_n3_c2[0] + cos_a * v_n3_c2[1]
    ])
    direction = direction / np.linalg.norm(direction)
    pos_ring[3] = pos_ring[2] + d_CN * direction

    # C5: from C4, C4-C5 distance, angle ∠N3-C4-C5 ≈ 122°
    v_c4_n3 = pos_ring[2] - pos_ring[3]
    ang_c4 = np.deg2rad(122.0)
    cos_a, sin_a = np.cos(ang_c4), np.sin(ang_c4)
    direction = np.array([
        cos_a * v_c4_n3[0] - sin_a * v_c4_n3[1],
        sin_a * v_c4_n3[0] + cos_a * v_c4_n3[1]
    ])
    direction = direction / np.linalg.norm(direction)
    pos_ring[4] = pos_ring[3] + d_CC * direction

    # Place H atoms: along the external angle bisector of the ring at each C
    pos = np.zeros((n_atoms, 2))
    pos[:6] = pos_ring

    c_ring_indices = [1, 3, 4, 5]  # C2, C4, C5, C6
    h_start = 6
    for j, ci in enumerate(c_ring_indices):
        # Find the two ring neighbours of this C
        prev_idx = (ci - 1) % 6
        next_idx = (ci + 1) % 6
        # Vectors from C to its two neighbours
        v1 = pos_ring[prev_idx] - pos_ring[ci]
        v2 = pos_ring[next_idx] - pos_ring[ci]
        # External bisector = -(v1/|v1| + v2/|v2|)  (points outward)
        v1_unit = v1 / np.linalg.norm(v1)
        v2_unit = v2 / np.linalg.norm(v2)
        direction = -(v1_unit + v2_unit)
        direction = direction / np.linalg.norm(direction)
        pos[h_start + j] = pos_ring[ci] + d_CH * direction

    # Masses
    masses = np.array([14.0, 12.0, 14.0, 12.0, 12.0, 12.0, 1.0, 1.0, 1.0, 1.0])

    # Atom types: 0=N, 1=C, 2=H
    types = np.array([0, 1, 0, 1, 1, 1, 2, 2, 2, 2])

    return pos, masses, types, labels


# ============================================================
# 2. Coulomb explosion dynamics
# ============================================================
# Use "convenient units":
#   length: Å
#   mass: amu
#   time: fs
#   charge: elementary charge e
#
# Coulomb force constant:
#   k * e^2 in (amu·Å^3/fs^2)  →  k_e * e^2 / (1 amu·Å^3/fs^2)
#
#   k_e = 8.98755e9 N·m²/C² = 8.98755e9 kg·m³/(s²·C²)
#   1 Å = 1e-10 m, 1 amu = 1.66054e-27 kg, 1 fs = 1e-15 s, e = 1.60218e-19 C
#
#   k_e * e^2 = 8.98755e9 * (1.60218e-19)^2 = 2.3071e-28 J·m
#             = 2.3071e-28 * 1e10  J·Å  (since 1 m = 1e10 Å)
#             = 2.3071e-18 J·Å
#             = 2.3071e-18 kg·m²/s²·Å
#   In target units (amu·Å³/fs²):
#     = 2.3071e-18 * (1/1.66054e-27) * (1e-15)^2 / (1e-10)^3   ... this is getting complicated
#
# Better approach: use the product k*e^2 directly
#   k_e * e^2 = 14.3996 eV·Å
#   1 eV = 1.60218e-19 J = 1.60218e-19 kg·m²/s²
#   k_e * e^2 = 14.3996 * 1.60218e-19 * 1e10  (convert Å to m? No...)
#
# Let's just work in atomic units for cleanliness:
#   1 a.u. length = 0.52918 Å (Bohr)
#   1 a.u. time = 2.4189e-2 fs
#   1 a.u. mass = m_e = 9.1094e-31 kg
#   1 amu = 1822.888 m_e
#   Coulomb constant k = 1 in a.u.
#   Charge q in units of e

def coulomb_explosion(pos0, masses, charges, t_max=100.0, n_steps=5000):
    """
    Simulate Coulomb explosion in 2D.
    
    Parameters:
        pos0: (N,2) initial positions in Bohr
        masses: (N,) masses in a.u. (m_e)
        charges: (N,) charges in e
        t_max: simulation time in a.u.
    
    Returns:
        t_eval: time points
        pos_t: (len(t_eval), N, 2) positions over time
        vel_t: (len(t_eval), N, 2) velocities over time
    """
    N = len(masses)
    
    def ode_system(t, y):
        """y = [x1, y1, vx1, vy1, x2, y2, vx2, vy2, ...]"""
        dydt = np.zeros(4 * N)
        for i in range(N):
            xi = y[4*i]
            yi = y[4*i + 1]
            dydt[4*i] = y[4*i + 2]      # dx/dt = vx
            dydt[4*i + 1] = y[4*i + 3]  # dy/dt = vy
            
            ax, ay = 0.0, 0.0
            for j in range(N):
                if i == j:
                    continue
                xj = y[4*j]
                yj = y[4*j + 1]
                dx = xi - xj
                dy = yi - yj
                r = np.sqrt(dx**2 + dy**2)
                if r < 1e-6:
                    continue
                force_mag = charges[i] * charges[j] / (r**3)  # k=1 in a.u.
                ax += force_mag * dx / masses[i]
                ay += force_mag * dy / masses[i]
            
            dydt[4*i + 2] = ax
            dydt[4*i + 3] = ay
        
        return dydt
    
    y0 = np.zeros(4 * N)
    for i in range(N):
        y0[4*i] = pos0[i, 0]
        y0[4*i + 1] = pos0[i, 1]
        # initial velocity = 0
    
    t_span = (0, t_max)
    t_eval = np.linspace(0, t_max, n_steps)
    
    sol = solve_ivp(ode_system, t_span, y0, t_eval=t_eval,
                    method='RK45', rtol=1e-8, atol=1e-10)
    
    t = sol.t
    pos_t = np.zeros((len(t), N, 2))
    vel_t = np.zeros((len(t), N, 2))
    for i in range(N):
        pos_t[:, i, 0] = sol.y[4*i]
        pos_t[:, i, 1] = sol.y[4*i + 1]
        vel_t[:, i, 0] = sol.y[4*i + 2]
        vel_t[:, i, 1] = sol.y[4*i + 3]
    
    return t, pos_t, vel_t


# ============================================================
# 3. Run simulations for all 4 charge configurations
# ============================================================

def run_all_configs():
    """Run PC simulation for all 4 possible C2+ locations."""
    pos_A, masses_amu, types, labels = build_pyrimidine()
    
    # Convert to atomic units
    bohr_per_angstrom = 1.0 / 0.529177
    pos_au = pos_A * bohr_per_angstrom
    masses_au = masses_amu * 1822.888  # amu → m_e
    
    c_indices = np.where(types == 1)[0]  # indices 1,3,4,5
    n_indices = np.where(types == 0)[0]  # indices 0,2
    h_indices = np.where(types == 2)[0]  # indices 6,7,8,9
    
    # t_max in a.u.: we want ~100 fs → 100 / 0.024189 ≈ 4134 a.u.
    t_max = 4000  # ~97 fs
    
    results = {}
    
    for c2p_idx in c_indices:
        charges = np.ones(10)  # all +1
        charges[c2p_idx] = 2    # one C gets +2
        
        t, pos_t, vel_t = coulomb_explosion(pos_au, masses_au, charges, t_max=t_max)
        
        # Final momenta (mass * velocity) in a.u.
        p_final = masses_au[:, np.newaxis] * vel_t[-1]
        
        results[int(c2p_idx)] = {
            'c2p_idx': c2p_idx,
            'charges': charges.copy(),
            't': t,
            'pos_t': pos_t,
            'vel_t': vel_t,
            'p_final': p_final,
            'labels': labels,
            'types': types,
            'c_indices': c_indices,
            'n_indices': n_indices,
            'h_indices': h_indices,
            'pos_au': pos_au,
            'masses_au': masses_au,
        }
    
    return results

# ============================================================
# 4. Generate angular correlation data
# ============================================================

def compute_angular_correlation(results):
    """
    For each charge configuration, enumerate all (H+, C2+, C+, N+) permutations
    and compute mutual angles.
    Returns list of (theta_H_C2, theta_H_N, theta_C_C2) tuples.
    """
    
    all_data = {'H_C2_N': [], 'C_C2_N': []}  # (angle1, angle2, config_id, c2p_label, perm_label)
    
    for c2p_idx, res in results.items():
        c_indices = res['c_indices']
        n_indices = res['n_indices']
        h_indices = res['h_indices']
        labels = res['labels']
        p_final = res['p_final']
        
        # C2+ is fixed (c2p_idx)
        # C+ from remaining C atoms
        c_remaining = [ci for ci in c_indices if ci != c2p_idx]
        
        for c_idx in c_remaining:
            for n_idx in n_indices:
                # H+ / C2+ / N+ angular correlation
                for h_idx in h_indices:
                    p_h = p_final[h_idx]
                    p_c2 = p_final[c2p_idx]
                    p_n = p_final[n_idx]
                    
                    theta_h_c2 = angle_between(p_h, p_c2)
                    theta_h_n = angle_between(p_h, p_n)
                    
                    all_data['H_C2_N'].append({
                        'theta_x': theta_h_c2,
                        'theta_y': theta_h_n,
                        'c2p_label': labels[c2p_idx],
                        'h_label': labels[h_idx],
                        'n_label': labels[n_idx],
                    })
                
                # C+ / C2+ / N+ angular correlation
                for c_idx2 in c_remaining:
                    p_c = p_final[c_idx2]
                    p_c2 = p_final[c2p_idx]
                    p_n = p_final[n_idx]
                    
                    theta_c_c2 = angle_between(p_c, p_c2)
                    theta_c_n = angle_between(p_c, p_n)
                    
                    all_data['C_C2_N'].append({
                        'theta_x': theta_c_c2,
                        'theta_y': theta_c_n,
                        'c2p_label': labels[c2p_idx],
                        'c_label': labels[c_idx2],
                        'n_label': labels[n_idx],
                    })
    
    return all_data


def angle_between(v1, v2):
    """Angle between two vectors in degrees."""
    dot = np.dot(v1, v2)
    norm = np.linalg.norm(v1) * np.linalg.norm(v2)
    if norm < 1e-12:
        return 0.0
    cos_theta = np.clip(dot / norm, -1.0, 1.0)
    return np.degrees(np.arccos(cos_theta))


# ============================================================
# 5. Newton plot for the best imaging unit
# ============================================================

def compute_newton_plot(results, c2p_idx):
    """
    Compute Newton plot for a specific C2+ configuration.
    Molecular frame: C2+ momentum along +x, N+ in xy plane.
    Returns momenta of all atoms in this frame.
    """
    res = results[c2p_idx]
    p_final = res['p_final']
    labels = res['labels']
    types = res['types']
    
    p_c2 = p_final[c2p_idx]
    
    # Find the N atom (there are two, pick one closest to being in xy-plane with C2+)
    # Actually per supplement: xy-plane is defined by C2+ and N+ momenta
    n_indices = res['n_indices']
    # Pick the N that gives the best-defined plane
    best_n = n_indices[0]
    p_n = p_final[best_n]
    
    # Build molecular frame
    x_axis = p_c2 / np.linalg.norm(p_c2)
    
    # N+ projected onto plane perpendicular to x
    p_n_perp = p_n - np.dot(p_n, x_axis) * x_axis
    if np.linalg.norm(p_n_perp) > 1e-12:
        y_axis = p_n_perp / np.linalg.norm(p_n_perp)
    else:
        # N is along x direction, use another atom
        for ci in res['c_indices']:
            if ci == c2p_idx:
                continue
            p_test = p_final[ci]
            p_perp = p_test - np.dot(p_test, x_axis) * x_axis
            if np.linalg.norm(p_perp) > 1e-12:
                y_axis = p_perp / np.linalg.norm(p_perp)
                break
        else:
            y_axis = np.array([-x_axis[1], x_axis[0]])
    
    # Project all momenta
    momenta_frame = np.zeros((10, 2))
    for i in range(10):
        momenta_frame[i, 0] = np.dot(p_final[i], x_axis)
        momenta_frame[i, 1] = np.dot(p_final[i], y_axis)
    
    # Normalize to proton momentum magnitude for display
    # Actually keep in a.u.
    
    return momenta_frame, labels, types


# ============================================================
# 6. Main: run everything and make plots
# ============================================================

print("=" * 60)
print("PC Coulomb Explosion Simulation — Pyrimidine (C4H4N2)")
print("=" * 60)

print("\n[1] Building molecular geometry...")
pos_A, masses_amu, types, labels_orig = build_pyrimidine()
bohr_per_angstrom = 1.0 / 0.529177
print(f"    Ring radius: ~1.37 Å")
print(f"    Atoms: {labels_orig}")
print(f"    Positions (Å):\n{pos_A}")

print("\n[2] Running Coulomb explosion for 4 charge configurations...")
results = run_all_configs()

for c2p_idx, res in results.items():
    p_final = res['p_final']
    p_mags = np.linalg.norm(p_final, axis=1)
    print(f"    C2+ = {res['labels'][c2p_idx]}: max |p| = {p_mags.max():.1f} a.u.")

print("\n[3] Computing angular correlations...")
ac_data = compute_angular_correlation(results)
print(f"    H/C2/N angle pairs: {len(ac_data['H_C2_N'])}")
print(f"    C/C2/N angle pairs: {len(ac_data['C_C2_N'])}")

print("\n[4] Computing Newton plot (C1 as C2+)...")
momenta_frame, labels, types = compute_newton_plot(results, 1)
print(f"    Molecular frame established.")

# ============================================================
# 7. Clustering: group duplicate angles into "units" like the paper
# ============================================================
from collections import defaultdict

h_data = ac_data['H_C2_N']
c_data = ac_data['C_C2_N']

def cluster_units(angle_data, eps_deg=8):
    """Group angle pairs within eps_deg into units. Returns (unit_id, center, members)."""
    points = np.array([[d['theta_x'], d['theta_y']] for d in angle_data])
    assigned = set()
    units = []
    for i in range(len(points)):
        if i in assigned:
            continue
        group = [i]
        assigned.add(i)
        for j in range(len(points)):
            if j in assigned:
                continue
            if np.linalg.norm(points[i] - points[j]) < eps_deg:
                group.append(j)
                assigned.add(j)
        center = np.mean(points[group], axis=0)
        perm_labels = [angle_data[k] for k in group]
        units.append((center, group, perm_labels))
    # Sort by x then y for stable numbering
    units.sort(key=lambda u: (round(u[0][0]), round(u[0][1])))
    return units

units_h = cluster_units(h_data)
units_c = cluster_units(c_data)

print(f"\n    Clustered H/C2/N into {len(units_h)} units")
print(f"    Clustered C/C2/N into {len(units_c)} units")

# ============================================================
# 8. Plotting — paper-style figures
# ============================================================
out_dir = '/home/asice-cloud/projects/air/sim'

# Colours matching paper
C_BLACK  = '#222222'
C_RED    = '#CC3333'
C_BLUE   = '#3366CC'
C_GRAY   = '#AAAAAA'
C_GREEN  = '#339966'

# ---- FIGURE 2 style: 2×2 = angular correlation (top row) + Newton (bottom row) ----
fig2, ((ax_h, ax_c), (ax_cn, ax_nh)) = plt.subplots(2, 2, figsize=(14, 14))

# ======== (a) H+/C2+/N+  angular correlation ========
for uid, (center, group, perms) in enumerate(units_h):
    n_perms = len(perms)
    radius = 3.5 + 1.5 * np.log1p(n_perms)
    circle = Circle(center, radius, fill=False, color=C_BLUE, linewidth=1.5, alpha=0.85)
    ax_h.add_patch(circle)
    offset = np.array([radius * 0.9, radius * 0.9])
    ax_h.annotate(str(uid + 1), center + offset, fontsize=8, fontweight='bold',
                  color=C_BLUE, ha='center', va='center')

for uid, (center, group, perms) in enumerate(units_h):
    perm_strs = []
    for p in perms:
        perm_strs.append(f"({p['h_label']},{p['c2p_label']},{p['n_label']})")
    unique_strs = sorted(set(perm_strs))
    print(f"  H-unit {uid+1}: θ=({center[0]:.0f}°,{center[1]:.0f}°) — {', '.join(unique_strs[:6])}"
          + (' ...' if len(unique_strs) > 6 else ''))

ax_h.set_xlabel(r'$\theta$(H$^+$, C$^{2+}$)   (deg)', fontsize=12)
ax_h.set_ylabel(r'$\theta$(H$^+$, N$^+$)   (deg)', fontsize=12)
ax_h.set_title('(a)  H$^+$ / C$^{2+}$ / N$^+$', fontsize=13, loc='left', fontweight='bold')
ax_h.set_xlim(0, 180)
ax_h.set_ylim(0, 180)
ax_h.set_xticks([0, 30, 60, 90, 120, 150, 180])
ax_h.set_yticks([0, 30, 60, 90, 120, 150, 180])
ax_h.set_aspect('equal')
ax_h.grid(True, alpha=0.12)

# ======== (b) C+/C2+/N+  angular correlation ========
for uid, (center, group, perms) in enumerate(units_c):
    n_perms = len(perms)
    radius = 3.5 + 1.5 * np.log1p(n_perms)
    circle = Circle(center, radius, fill=False, color=C_RED, linewidth=1.5, alpha=0.85)
    ax_c.add_patch(circle)
    offset = np.array([radius * 0.9, radius * 0.9])
    ax_c.annotate(str(uid + 1), center + offset, fontsize=8, fontweight='bold',
                  color=C_RED, ha='center', va='center')

for uid, (center, group, perms) in enumerate(units_c):
    perm_strs = []
    for p in perms:
        perm_strs.append(f"({p['c_label']},{p['c2p_label']},{p['n_label']})")
    unique_strs = sorted(set(perm_strs))
    print(f"  C-unit {uid+1}: θ=({center[0]:.0f}°,{center[1]:.0f}°) — {', '.join(unique_strs[:6])}"
          + (' ...' if len(unique_strs) > 6 else ''))

ax_c.set_xlabel(r'$\theta$(C$^+$, C$^{2+}$)   (deg)', fontsize=12)
ax_c.set_ylabel(r'$\theta$(C$^+$, N$^+$)   (deg)', fontsize=12)
ax_c.set_title('(b)  C$^+$ / C$^{2+}$ / N$^+$', fontsize=13, loc='left', fontweight='bold')
ax_c.set_xlim(0, 180)
ax_c.set_ylim(0, 180)
ax_c.set_xticks([0, 30, 60, 90, 120, 150, 180])
ax_c.set_yticks([0, 30, 60, 90, 120, 150, 180])
ax_c.set_aspect('equal')
ax_c.grid(True, alpha=0.12)

# ======== (c) Newton: C & N frame ========
mom_c1, labels_c1, types_c1 = compute_newton_plot(results, 1)

for i in range(10):
    px, py = mom_c1[i, 0], mom_c1[i, 1]
    if types_c1[i] == 0:
        ax_cn.scatter(px, py, c=C_RED, marker='s', s=90, zorder=5, edgecolors='white', linewidth=0.8)
        ax_cn.annotate(labels_c1[i], (px, py), fontsize=9, fontweight='bold', color=C_RED,
                       textcoords="offset points", xytext=(5, 5))
    elif types_c1[i] == 1:
        ax_cn.scatter(px, py, c=C_BLACK, marker='o', s=90, zorder=5, edgecolors='white', linewidth=0.8)
        ax_cn.annotate(labels_c1[i], (px, py), fontsize=9, fontweight='bold', color=C_BLACK,
                       textcoords="offset points", xytext=(5, 5))

ax_cn.text(0.02, 0.98, 'C$^{2+}$ = C2  (PC model)', transform=ax_cn.transAxes,
           fontsize=9, va='top', bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
ax_cn.axhline(0, color=C_GRAY, linewidth=0.5, linestyle='--')
ax_cn.axvline(0, color=C_GRAY, linewidth=0.5, linestyle='--')
ax_cn.set_xlabel(r'$p_x$  (C$^{2+}$ direction)   (a.u.)', fontsize=12)
ax_cn.set_ylabel(r'$p_y$   (a.u.)', fontsize=12)
ax_cn.set_title('(c)  Newton plot:  C & N  frame', fontsize=13, loc='left', fontweight='bold')
ax_cn.set_aspect('equal')

# ======== (d) Newton: N & H frame ========
for i in range(10):
    px, py = mom_c1[i, 0], mom_c1[i, 1]
    if types_c1[i] == 0:
        ax_nh.scatter(px, py, c=C_RED, marker='s', s=55, zorder=4, alpha=0.5, edgecolors='white', linewidth=0.5)
        ax_nh.annotate(labels_c1[i], (px, py), fontsize=7, color=C_RED, alpha=0.7,
                       textcoords="offset points", xytext=(5, 5))
    elif types_c1[i] == 1:
        ax_nh.scatter(px, py, c=C_GRAY, marker='o', s=25, zorder=3, alpha=0.3)
    else:
        ax_nh.scatter(px, py, c=C_BLUE, marker='^', s=120, zorder=5, edgecolors='white', linewidth=0.8)
        ax_nh.annotate(labels_c1[i], (px, py), fontsize=9, fontweight='bold', color=C_BLUE,
                       textcoords="offset points", xytext=(5, 5))

ax_nh.axhline(0, color=C_GRAY, linewidth=0.5, linestyle='--')
ax_nh.axvline(0, color=C_GRAY, linewidth=0.5, linestyle='--')
ax_nh.set_xlabel(r'$p_x$  (C$^{2+}$ direction)   (a.u.)', fontsize=12)
ax_nh.set_ylabel(r'$p_y$   (a.u.)', fontsize=12)
ax_nh.set_title('(d)  Newton plot:  N & H  frame', fontsize=13, loc='left', fontweight='bold')
ax_nh.set_aspect('equal')

# Overall title
fig2.suptitle('PC Coulomb Explosion Simulation — Pyrimidine (C$_4$H$_4$N$_2$)\n'
              '112.5 keV/u  C$^{5+}$   |   Equilibrium geometry → multi-ionized → Coulomb explosion',
              fontsize=14, fontweight='bold', y=0.99)

plt.tight_layout(rect=[0, 0, 1, 0.97])
fig2.savefig(f'{out_dir}/fig2_simulation.pdf', dpi=200, bbox_inches='tight')
fig2.savefig(f'{out_dir}/fig2_simulation.png', dpi=200, bbox_inches='tight')
print(f"\n[5a] Combined Fig. 2 → {out_dir}/fig2_simulation.*")


# ---- Figure S2: C-H evolution (Supp. Fig. S2 style) ----
fig_ch, ax_ch = plt.subplots(figsize=(8, 5))

res = results[1]
t, pos_t = res['t'], res['pos_t']
t_fs = t * 0.024189

c_indices_all = np.where(types == 1)[0]
h_indices_all = np.where(types == 2)[0]
colors_ch = plt.cm.viridis(np.linspace(0.15, 0.9, len(c_indices_all) * len(h_indices_all)))

pair_idx = 0
for ci in c_indices_all:
    for hi in h_indices_all:
        dists = np.sqrt(np.sum((pos_t[:, ci] - pos_t[:, hi])**2, axis=1)) / bohr_per_angstrom
        ax_ch.plot(t_fs, dists, color=colors_ch[pair_idx], alpha=0.6, linewidth=0.8)
        pair_idx += 1

ax_ch.axvline(0.24, color=C_GRAY, linestyle='--', linewidth=2, alpha=0.8)
ax_ch.text(0.24, ax_ch.get_ylim()[1] * 0.92, ' ~0.24 fs\n (interaction time)',
           fontsize=9, ha='center', va='top', color=C_GRAY,
           bbox=dict(boxstyle='round', facecolor='white', alpha=0.7))

# Inset: zoom-in on 0-1 fs
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
ax_ins = inset_axes(ax_ch, width='40%', height='35%', loc='lower right',
                    bbox_to_anchor=(0, 0.1, 1, 1), bbox_transform=ax_ch.transAxes)
pair_idx = 0
for ci in c_indices_all:
    for hi in h_indices_all:
        dists = np.sqrt(np.sum((pos_t[:, ci] - pos_t[:, hi])**2, axis=1)) / bohr_per_angstrom
        ax_ins.plot(t_fs, dists, color=colors_ch[pair_idx], alpha=0.6, linewidth=0.8)
        pair_idx += 1
ax_ins.axvline(0.24, color=C_GRAY, linestyle='--', linewidth=1.5, alpha=0.8)
ax_ins.set_xlim(0, 0.5)
ax_ins.set_xlabel('Time [fs]', fontsize=7)
ax_ins.set_ylabel('C-H [Å]', fontsize=7)
ax_ins.tick_params(labelsize=6)

ax_ch.set_xlabel('Time  [fs]', fontsize=12)
ax_ch.set_ylabel('C–H distance  [Å]', fontsize=12)
ax_ch.set_title('C–H distance evolution  (≡ Supp. Fig. S2)', fontsize=12, loc='left')
ax_ch.set_xlim(0, 10)
ax_ch.grid(True, alpha=0.15)

plt.tight_layout()
fig_ch.savefig(f'{out_dir}/figS2_ch_evolution.pdf', dpi=150, bbox_inches='tight')
fig_ch.savefig(f'{out_dir}/figS2_ch_evolution.png', dpi=150, bbox_inches='tight')
print(f"[5c] C-H evolution         → {out_dir}/figS2_ch_evolution.*")


# ---- Summary of all 3 figures ----
print(f"\n[5] All plots saved to {out_dir}/")

# ============================================================
# 8. Print angle data table
# ============================================================
print("\n" + "=" * 60)
print("ANGULAR CORRELATION DATA (pyrimidine)")
print("=" * 60)

print("\n--- H+/C2+/N+ angle pairs ---")
print(f"{'C2+':>6s}  {'H+':>6s}  {'N+':>6s}  {'θ(H,C2)':>9s}  {'θ(H,N)':>9s}")
print("-" * 50)
for d in sorted(h_data, key=lambda x: (x['theta_x'], x['theta_y']))[:30]:
    print(f"{d['c2p_label']:>6s}  {d['h_label']:>6s}  {d['n_label']:>6s}  "
          f"{d['theta_x']:8.1f}°  {d['theta_y']:8.1f}°")

print("\n--- C+/C2+/N+ angle pairs ---")
print(f"{'C2+':>6s}  {'C+':>6s}  {'N+':>6s}  {'θ(C,C2)':>9s}  {'θ(C,N)':>9s}")
print("-" * 50)
for d in sorted(c_data, key=lambda x: (x['theta_x'], x['theta_y']))[:30]:
    print(f"{d['c2p_label']:>6s}  {d['c_label']:>6s}  {d['n_label']:>6s}  "
          f"{d['theta_x']:8.1f}°  {d['theta_y']:8.1f}°")

# ============================================================
# 9. Momentum table
# ============================================================
print("\n" + "=" * 60)
print("FINAL MOMENTA (C1 as C2+, in a.u.)")
print("=" * 60)
res = results[1]
p_final = res['p_final']
p_mags = np.linalg.norm(p_final, axis=1)
print(f"{'Atom':>6s}  {'Type':>6s}  {'|p|':>8s}  {'px':>8s}  {'py':>8s}")
print("-" * 45)
for i in range(10):
    type_str = ['N', 'C', 'H'][types[i]]
    print(f"{labels[i]:>6s}  {type_str:>6s}  {p_mags[i]:7.1f}  {p_final[i,0]:7.1f}  {p_final[i,1]:7.1f}")

print("\nDone!")
