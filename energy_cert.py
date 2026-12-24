"""First ride-through certificate for the OpenIBR SMIB model: a transient-energy (Lyapunov) function.

Post-fault system (V = 1): with omega = 2*pi*df, M d(omega)/dt = pm - pe - damping, M = H / (pi f0),
pe = (E/X) sin(delta). Energy W = 1/2 M omega^2 - P0 delta - (E/X) cos(delta). Without damping W is conserved,
with the damper and droop it can only fall, so if the state at fault clearing has W below W_cr (the energy at the
unstable equilibrium delta_u = pi - delta_s, omega = 0) the machine cannot slip a pole: ride-through is certified.

This is the classical certificate. Its assumptions are what the next version has to remove:
  (1) the governor output pm stays at P0 after clearing (droop moves it slightly),
  (2) the damper washout and the RMS-limiter lag are treated as purely dissipative or absent after clearing.
So here it is a test: does it ever certify a case the full model says fails? Any such case shows exactly where the
assumptions break.
"""
import numpy as np
from openibr_smib import DEF, simulate

def fault_state(P0, Xg, Vf, Tf, p=DEF, dt=5e-4):
    """Run the full model through the fault and return (delta, df) at the clearing instant."""
    P0, Xg, Vf, Tf = np.broadcast_arrays(*map(np.asarray, (P0, Xg, Vf, Tf)))
    X = p['Xs'] + Xg; E = p['E']
    d = np.arcsin(np.clip(P0 * X / E, -1, 1)); df = np.zeros_like(d); dfl = np.zeros_like(d)
    pm = P0.astype(float).copy(); irms = np.abs(E * np.exp(1j * d) - 1.0) / X
    t = 0.0; done = np.zeros(d.shape, bool); dc = d.copy(); dfc = df.copy()
    tmax = float(np.max(Tf)) + dt
    while t < tmax:
        live = t < Tf
        V = np.where(live, Vf, 1.0)
        I = np.abs(E * np.exp(1j * d) - V) / X
        s = np.minimum(1.0, p['Ilim'] / np.maximum(irms, 1e-9))
        pe = s * E * V * np.sin(d) / X
        ddf = p['f0'] / (2 * p['H']) * (pm - pe - p['kDamper'] * (df - dfl))
        nd = d + 2 * np.pi * df * dt; ndf = np.clip(df + ddf * dt, -5, 5)
        dfl = dfl + p['wd'] * (df - dfl) * dt
        pm = np.clip(pm + p['wd'] * (P0 + np.clip(-p['kDroop'] * df, -1, 1) - pm) * dt, -p['pmmax'], p['pmmax'])
        irms = irms + p['wa'] * (I - irms) * dt
        d = np.where(live, nd, d); df = np.where(live, ndf, df)
        t += dt
    return d, df

def certify(P0, Xg, Vf, Tf, p=DEF):
    P0, Xg, Vf, Tf = np.broadcast_arrays(*map(np.asarray, (P0, Xg, Vf, Tf)))
    X = p['Xs'] + Xg; E = p['E']; M = p['H'] / (np.pi * p['f0'])
    feas = np.abs(P0 * X / E) < 1
    ds = np.arcsin(np.clip(P0 * X / E, -1, 1)); du = np.pi - ds
    W = lambda d, w: 0.5 * M * w**2 - P0 * d - (E / X) * np.cos(d)
    dc, dfc = fault_state(P0, Xg, Vf, Tf, p)
    return feas & (W(dc, 2 * np.pi * dfc) < W(du, 0.0))

if __name__ == "__main__":
    P0s = np.array([0.5, 0.8, 1.0]); Xgs = np.array([0.0, 0.1, 0.3, 0.5, 0.8])
    Vfs = np.linspace(0.0, 0.8, 9); Tfs = np.array([0.05, 0.1, 0.15, 0.2, 0.3, 0.5])
    G = np.meshgrid(P0s, Xgs, Vfs, Tfs, indexing='ij')
    ok, _ = simulate(*G)
    cert = certify(*G)
    n = ok.size
    print(f"cases {n}: ride through {int(ok.sum())}, certified {int(cert.sum())}")
    print(f"certified and rode through: {int((cert & ok).sum())}")
    print(f"certified but FAILED (unsound): {int((cert & ~ok).sum())}")
    print(f"rode through but not certified (conservative): {int((~cert & ok).sum())}")
    bad = np.argwhere(cert & ~ok)
    for i, j, a, b in bad[:10]:
        print(f"  unsound: P0={P0s[i]} Xg={Xgs[j]} Vf={Vfs[a]:.1f} Tf={Tfs[b]}")
