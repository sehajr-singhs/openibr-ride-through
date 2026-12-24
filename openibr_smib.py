"""Reduced phasor model of OpenIBR's machine_model_A against an infinite bus (SMIB).

States follow OpenIBR's C code (gfm_essentials/machine_model_A.c, current_limiting_A):
  delta   rotor angle vs the grid [rad]
  df      rotor frequency deviation [Hz]          df' = f0/(2H) (pm - pe - pdamp)
  dflpf   damper washout state [Hz]               dflpf' = wd (df - dflpf); pdamp = kD (df - dflpf)
  pm      governor output [pu]                    pm' = wd (P0 + clamp(-kDroop df) - pm), clamped +-1.2
  irms    RMS current estimate [pu]               irms' = wa (|I| - irms)   (limiter lag, wAnalyzer)
Electrical part is quasi-static: I = (E e^{j delta} - V) / (j (Xs + Xg)), V = grid voltage (dips during a fault).
RMS limiting scales the delivered current by s = min(1, Ilim / irms), so pe = s * E V sin(delta) / (Xs + Xg).
Simplifications (stated on purpose): no stator resistance, no peak limiter, constant exciter voltage E,
balanced faults only, quasi-static network. This is the model the certificate is built on; the EMT check
against OpenIBR's PSCAD/Simulink models is what measures how far reality is from it.
"""
import numpy as np

DEF = dict(H=2.5, kDroop=1.0, kDamper=2.0, wd=3.33, Xs=0.3, Ilim=1.5, wa=50.0, f0=60.0, pmmax=1.2, E=1.0)

def simulate(P0, Xg, Vf, Tf, p=DEF, T=4.0, dt=5e-4, tf0=0.5):
    """Vectorized over arrays P0, Xg, Vf, Tf (same shape). Returns (ok, delta_max, trace-free summary)."""
    P0, Xg, Vf, Tf = np.broadcast_arrays(*map(np.asarray, (P0, Xg, Vf, Tf)))
    X = p['Xs'] + Xg
    E = p['E']
    # pre-fault equilibrium at V = 1: E sin(d0) / X = P0
    s0 = np.clip(P0 * X / E, -1.0, 1.0)
    pre_ok = np.abs(P0 * X / E) < 1.0
    d = np.arcsin(s0); df = np.zeros_like(d); dfl = np.zeros_like(d); pm = P0.astype(float).copy()
    irms = np.abs(E * np.exp(1j * d) - 1.0) / X
    dmax = np.abs(d).copy(); slipped = ~pre_ok
    n = int(T / dt)
    for k in range(n):
        t = k * dt
        V = np.where((t >= tf0) & (t < tf0 + Tf), Vf, 1.0)
        I = np.abs(E * np.exp(1j * d) - V) / X
        s = np.minimum(1.0, p['Ilim'] / np.maximum(irms, 1e-9))
        pe = s * E * V * np.sin(d) / X
        pdamp = p['kDamper'] * (df - dfl)
        droop = np.clip(-p['kDroop'] * df, -1.0, 1.0)
        ddf = p['f0'] / (2 * p['H']) * (pm - pe - pdamp)
        d = d + 2 * np.pi * df * dt
        df = np.clip(df + ddf * dt, -5.0, 5.0)
        dfl = dfl + p['wd'] * (df - dfl) * dt
        pm = np.clip(pm + p['wd'] * (P0 + droop - pm) * dt, -p['pmmax'], p['pmmax'])
        irms = irms + p['wa'] * (I - irms) * dt
        dmax = np.maximum(dmax, np.abs(d))
        slipped |= np.abs(d) > np.pi        # pole slip = loss of synchronism
    settled = (np.abs(df) < 0.05)
    ok = ~slipped & settled
    return ok, dmax

if __name__ == "__main__":
    P0s = np.array([0.5, 0.8, 1.0]); Xgs = np.array([0.0, 0.1, 0.3, 0.5, 0.8])
    Vfs = np.linspace(0.0, 0.8, 9); Tfs = np.array([0.05, 0.1, 0.15, 0.2, 0.3, 0.5])
    G = np.meshgrid(P0s, Xgs, Vfs, Tfs, indexing='ij')
    ok, dmax = simulate(*G)
    print("cases", ok.size, "ride-through", int(ok.sum()), "fail", int((~ok).sum()))
    for i, P0 in enumerate(P0s):
        for j, Xg in enumerate(Xgs):
            # longest fault survived at each depth
            row = []
            for a, Vf in enumerate(Vfs):
                surv = Tfs[ok[i, j, a]]
                row.append(f"{surv.max():.2f}" if surv.size else " -- ")
            print(f"P0={P0:.1f} Xg={Xg:.1f} | " + " ".join(row))
