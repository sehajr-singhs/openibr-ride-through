"""Trace-level simulator for the OpenIBR machine_model_A SMIB model, with time-varying grid voltage.

Same equations as openibr_smib.simulate (see that docstring), but:
  * the grid voltage is any function V(t) (so IEEE 2800 / ERCOT ride-through profiles can be played in),
  * the grid reactance can change in time (SCR steps),
  * the full state history is returned for plotting.
"""
import numpy as np
from openibr_smib import DEF


def run(P0, Xg, Vfun, p=DEF, T=4.0, dt=5e-4, Xgfun=None, limiter=True):
    """Simulate one case. Vfun(t) -> grid voltage magnitude. Xgfun(t) -> grid reactance (overrides Xg)."""
    E = p['E']
    X0 = p['Xs'] + Xg
    if abs(P0 * X0 / E) >= 1:
        raise ValueError("no pre-fault equilibrium")
    d = np.arcsin(P0 * X0 / E); df = 0.0; dfl = 0.0; pm = P0
    irms = abs(E * np.exp(1j * d) - 1.0) / X0
    n = int(T / dt)
    out = {k: np.empty(n) for k in ("t", "V", "delta", "df", "pm", "pe", "irms", "s")}
    slip_t = None
    for k in range(n):
        t = k * dt
        V = Vfun(t)
        X = p['Xs'] + (Xgfun(t) if Xgfun else Xg)
        I = abs(E * np.exp(1j * d) - V) / X
        s = min(1.0, p['Ilim'] / max(irms, 1e-9)) if limiter else 1.0
        pe = s * E * V * np.sin(d) / X
        for key, val in (("t", t), ("V", V), ("delta", d), ("df", df), ("pm", pm), ("pe", pe), ("irms", irms), ("s", s)):
            out[key][k] = val
        ddf = p['f0'] / (2 * p['H']) * (pm - pe - p['kDamper'] * (df - dfl))
        d = d + 2 * np.pi * df * dt
        df = float(np.clip(df + ddf * dt, -5.0, 5.0))
        dfl = dfl + p['wd'] * (df - dfl) * dt
        pm = float(np.clip(pm + p['wd'] * (P0 + np.clip(-p['kDroop'] * df, -1, 1) - pm) * dt, -p['pmmax'], p['pmmax']))
        irms = irms + p['wa'] * (I - irms) * dt
        if slip_t is None and abs(d) > np.pi:
            slip_t = t
    out["slip_t"] = slip_t
    out["ok"] = slip_t is None and abs(df) < 0.05
    return out


def fault(Vf, t0, Tf):
    return lambda t: Vf if t0 <= t < t0 + Tf else 1.0


def profile(path, t0=0.5):
    """Load an OpenIBR/PSCAD test profile (time, value pairs, '!' comments, ENDFILE) as a step-interpolated V(t)."""
    pts = []
    for line in open(path):
        line = line.strip()
        if not line or line.startswith("!") or line.startswith("ENDFILE"):
            continue
        a = line.split()
        pts.append((float(a[0]), float(a[1])))
    tt = np.array([q[0] for q in pts]); vv = np.array([q[1] for q in pts])
    return lambda t: float(np.interp(t - t0, tt, vv)), tt, vv
