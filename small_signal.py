"""Small-signal check of OpenIBR machine_model_A's mechanical loop against the tuning guide (Doc 2).

States: delta [rad], df [Hz], df_lpf [Hz] (damper washout), pm [pu] (governor LPF with droop).
Linearized around an operating point against a Thevenin grid, same equations as machine_model_A.c:
  delta' = 2 pi df
  df'    = f0/(2H) (pm - s delta - kD (df - df_lpf)),   s = E V cos(delta0) / X
  df_lpf'= wd (df - df_lpf)
  pm'    = wd (-kDroop df - pm)
The guide's critical-damping formula uses only the first two (rotor + damper without washout).
"""
import numpy as np

def A(kD, kDroop, X, H=2.5, f0=60.0, tau_d=0.3, P0=0.0, E=1.0, V=1.0):
    wd = 1 / tau_d; kin = f0 / (2 * H)
    s = E * V * np.cos(np.arcsin(P0 * X / (E * V))) / X
    return np.array([[0, 2 * np.pi, 0, 0],
                     [-kin * s, -kin * kD, kin * kD, kin],
                     [0, wd, -wd, 0],
                     [0, -wd * kDroop, 0, -wd]])

def least_damped(M):
    ev = np.linalg.eigvals(M)
    osc = [e for e in ev if abs(e.imag) > 1e-9]
    e = min(osc, key=lambda e: -e.real / abs(e))
    return -e.real / abs(e), abs(e.imag)

if __name__ == "__main__":
    print("guide's two-state formula, X = 0.45: kD_crit =", round(2 * np.sqrt((2 * np.pi / 0.45) / 12.0), 2))
    print(f"{'X':>5} {'kDroop':>6} {'kD':>5} {'zeta_min':>8} {'mode rad/s':>10}")
    for X in (0.45, 0.3):
        for kDroop in (0.0, 1.0):
            for kD in (1.0, 2.0, 2.16, 3.0, 4.0):
                z, w = least_damped(A(kD, kDroop, X))
                print(f"{X:5.2f} {kDroop:6.1f} {kD:5.2f} {z:8.3f} {w:10.2f}")
