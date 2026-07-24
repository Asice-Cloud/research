"""
Demonstrate non-unique mapping avoidance.
Compare: (a) ONE charge config → two structures can match → ambiguity
         (b) TWO charge configs → only the true structure matches both
"""
import numpy as np
import matplotlib.pyplot as plt
import matplotlib
matplotlib.rcParams.update({'font.size': 10})

# ============================================================
# 1. Two candidate structures for a simple 3-atom molecule
# ============================================================
# Sayler's example precisely:
# Structure A: A1 at vertex(top), A2 at base-left, A3 at base-right
# Structure B: A1 at base-left, A2 at vertex(top), A3 at base-right
#
# These are two DIFFERENT spatial arrangements.
#
# When vertex-atom = +2:
#   A: A1²⁺(top), A2⁺(L), A3⁺(R)  → pattern X
#   B: A2²⁺(top), A1⁺(L), A3⁺(R)  → pattern X  (SAME! vertex=+2 in both)
#   → CANNOT distinguish A from B
#
# When base-atom = +2 (use A3, which is base-right in BOTH):
#   A: A1⁺(top), A2⁺(L), A3²⁺(R)  → pattern Y
#   B: A2⁺(top), A1⁺(L), A3²⁺(R)  → pattern Z  (DIFFERENT! top-atom mass differs)
#   → CAN distinguish!

pos_A = np.array([
    [0.0, 2.0],     # A1 at top (vertex)
    [-1.5, 0.0],    # A2 bottom-left (base)
    [1.5, 0.0]      # A3 bottom-right (base)
])
pos_B = np.array([
    [-1.5, 0.0],    # A1 bottom-left (base)
    [0.0, 2.0],     # A2 at top (vertex)
    [1.5, 0.0]      # A3 bottom-right (base)
])

def coulomb_3body(pos, charge_assign):
    """Approximate Coulomb explosion: integrate to get final momentum."""
    masses = np.array([12.0, 12.0, 12.0])
    charges = charge_assign
    dt = 0.01
    n_steps = 20000
    vel = np.zeros((3, 2))
    p = pos.copy()
    for _ in range(n_steps):
        for i in range(3):
            ax, ay = 0.0, 0.0
            for j in range(3):
                if i == j:
                    continue
                dx = p[i, 0] - p[j, 0]
                dy = p[i, 1] - p[j, 1]
                r = np.sqrt(dx**2 + dy**2)
                if r < 1e-8:
                    continue
                f = charges[i] * charges[j] / (r**3)
                ax += f * dx / masses[i]
                ay += f * dy / masses[i]
            vel[i, 0] += ax * dt
            vel[i, 1] += ay * dt
            p[i, 0] += vel[i, 0] * dt
            p[i, 1] += vel[i, 1] * dt
    return masses[:, np.newaxis] * vel

# ============================================================
# 2. Scenario 1: Only ONE charge configuration (A1 gets +2)
# ============================================================
charges_config1 = np.array([2, 1, 1])  # A1=+2, A2=A3=+1

pA_c1 = coulomb_3body(pos_A, charges_config1)
pB_c1 = coulomb_3body(pos_B, charges_config1)

# Calculate the angle between A2 and A3 momenta (relative to A1)
# This is the "angular correlation" — what the experiment would measure
def angles(p):
    """Return angles between p1-p2, p1-p3 (degrees)."""
    theta_12 = np.degrees(np.arccos(np.clip(
        np.dot(p[0], p[1]) / (np.linalg.norm(p[0]) * np.linalg.norm(p[1])), -1, 1)))
    theta_13 = np.degrees(np.arccos(np.clip(
        np.dot(p[0], p[2]) / (np.linalg.norm(p[0]) * np.linalg.norm(p[2])), -1, 1)))
    return theta_12, theta_13

t12_A1, t13_A1 = angles(pA_c1)
t12_B1, t13_B1 = angles(pB_c1)

# ============================================================
# 3. Scenario 2: Another charge configuration (A2 gets +2)
# ============================================================
charges_config2 = np.array([1, 2, 1])  # A2=+2, A1=A3=+1

pA_c2 = coulomb_3body(pos_A, charges_config2)
pB_c2 = coulomb_3body(pos_B, charges_config2)

t12_A2, t13_A2 = angles(pA_c2)
t23_A2 = np.degrees(np.arccos(np.clip(
    np.dot(pA_c2[0], pA_c2[2]) / (np.linalg.norm(pA_c2[0]) * np.linalg.norm(pA_c2[2])), -1, 1)))

t12_B2, t13_B2 = angles(pB_c2)

# ============================================================
# 4. Print results
# ============================================================
print("=" * 70)
print("Three-body non-unique mapping demonstration")
print("=" * 70)
print()
print("Structure A: triangle apex UP     △")
print("Structure B: triangle apex DOWN   ▽")
print()

print("--- Charge config 1: A1 = +2, A2 = A3 = +1 ---")
print(f"Structure A: θ(A1-A2)={t12_A1:.1f}°, θ(A1-A3)={t13_A1:.1f}°")
print(f"Structure B: θ(A1-A2)={t12_B1:.1f}°, θ(A1-A3)={t13_B1:.1f}°")
match_1 = abs(t12_A1 - t12_B1) < 1 and abs(t13_A1 - t13_B1) < 1
print(f"Do they match? {'YES — CANNOT distinguish!' if match_1 else 'NO — can distinguish'}")
print()

print("--- Charge config 2: A2 = +2, A1 = A3 = +1 ---")
print(f"Structure A: θ(A2-A1)={t12_A2:.1f}°, θ(A2-A3)={t23_A2:.1f}°")
print(f"Structure B: θ(A2-A1)={t12_B2:.1f}°, θ(A2-A3)={t13_B2:.1f}°")
match_2 = abs(t12_A2 - t12_B2) < 1 and abs(t23_A2 - t13_B2) < 1
print(f"Do they match? {'YES — CANNOT distinguish!' if match_2 else 'NO — can distinguish'}")
print()

print("=" * 70)
print("CONCLUSION:")
if match_1 and not match_2:
    print("With ONLY config 1 → A and B look identical (non-unique mapping)")
    print("With BOTH configs   → config 2 separates them")
    print("→ Having multiple charge configs in the same experiment eliminates ambiguity")
elif not match_1:
    print("These two structures are distinguishable even with one config.")
    print("But for more complex symmetries, multiple configs are needed.")
print()

# ============================================================
# 5. Relate to the paper
# ============================================================
print("=" * 70)
print("HOW THIS RELATES TO THE PAPER")
print("=" * 70)
print("""
In the paper's C4H4N2 experiment:
  - There are 4 carbon atoms (C1, C2, C3, C4)
  - In the measured angular correlation spectrum (Fig 2),
    some units come from C²⁺=C1, others from C²⁺=C2, etc.
  - ALL four charge configurations are present in the SAME dataset

The angular correlation spectrum shows ALL 14+ units simultaneously.
Each group of units (same C²⁺) is an independent "check" on the structure.

If the reconstructed structure is WRONG:
  → It might accidentally match the units from C²⁺=C1
  → But it will FAIL to match the units from C²⁺=C2
  → Total failure = wrong structure is ruled out

If the reconstructed structure is CORRECT:
  → It matches the units from C²⁺=C1  ✓
  → It matches the units from C²⁺=C2  ✓
  → It matches the units from C²⁺=C3  ✓
  → It matches the units from C²⁺=C4  ✓
  → ALL four cross-checks pass → structure confirmed

The paper doesn't "solve" non-unique mapping mathematically.
It makes it IMPOSSIBLE IN PRACTICE — because a false structure 
would have to coincidentally pass 4 independent geometric tests,
which is statistically impossible for a complex molecule.
""")
