"""Corrected reduced model (v2). In machine_model_A.c the rotor's electrical power is
pElec = power_analyzer(v_ac, i_ref): measured terminal voltage times the machine's OWN current reference, taken
BEFORE current_limiting_A scales it. v1 (openibr_smib.py) wrongly scaled the rotor's power by the limiter.

Quasi-static phasors, rotor frame of the grid: emf E e^{j delta} behind jXs, grid V behind jXg.
i_ref = (E e^{jd} - v_t) / (jXs)     (unlimited machine current)
i_act = s * i_ref,  s = min(1, Ilim / irms)   (limiter scales what the bridge delivers)
v_t   = V + jXg i_act
=> i_ref = (E e^{jd} - V) / (j (Xs + s Xg)),  v_t = V + jXg s i_ref,  pe_rotor = Re(v_t conj(i_ref)).
irms tracks |i_ref| (the limiter's estimate of the requested current).
"""
import numpy as np
from openibr_smib import DEF

def simulate(P0, Xg, Vf, Tf, p=DEF, T=4.0, dt=5e-4, tf0=0.5, limiter=True):
    P0, Xg, Vf, Tf = np.broadcast_arrays(*map(np.asarray, (P0, Xg, Vf, Tf)))
    E = p['E']; Xs = p['Xs']; X = Xs + Xg
    pre_ok = np.abs(P0 * X / E) < 1.0
    d = np.arcsin(np.clip(P0 * X / E, -1, 1)); df = np.zeros_like(d); dfl = np.zeros_like(d); pm = P0.astype(float).copy()
    irms = np.abs(E * np.exp(1j * d) - 1.0) / X
    dmax = np.abs(d).copy(); slipped = ~pre_ok
    for k in range(int(T / dt)):
        t = k * dt
        V = np.where((t >= tf0) & (t < tf0 + Tf), Vf, 1.0)
        s = np.minimum(1.0, p['Ilim'] / np.maximum(irms, 1e-9)) if limiter else np.ones_like(d)
        iref = (E * np.exp(1j * d) - V) / (1j * (Xs + s * Xg))
        vt = V + 1j * Xg * s * iref
        pe = np.real(vt * np.conj(iref))
        ddf = p['f0'] / (2 * p['H']) * (pm - pe - p['kDamper'] * (df - dfl))
        d = d + 2 * np.pi * df * dt
        df = np.clip(df + ddf * dt, -5.0, 5.0)
        dfl = dfl + p['wd'] * (df - dfl) * dt
        pm = np.clip(pm + p['wd'] * (P0 + np.clip(-p['kDroop'] * df, -1, 1) - pm) * dt, -p['pmmax'], p['pmmax'])
        irms = irms + p['wa'] * (np.abs(iref) - irms) * dt
        dmax = np.maximum(dmax, np.abs(d)); slipped |= np.abs(d) > np.pi
    return ~slipped & (np.abs(df) < 0.05), dmax


def clearing_state(P0, Xg, Vf, Tf, p=DEF, dt=5e-4):
    """State (delta, df) at fault clearing under the v2 dynamics."""
    P0, Xg, Vf, Tf = np.broadcast_arrays(*map(np.asarray, (P0, Xg, Vf, Tf)))
    E = p['E']; Xs = p['Xs']; X = Xs + Xg
    d = np.arcsin(np.clip(P0 * X / E, -1, 1)); df = np.zeros_like(d); dfl = np.zeros_like(d); pm = P0.astype(float).copy()
    irms = np.abs(E * np.exp(1j * d) - 1.0) / X
    t = 0.0
    while t < float(np.max(Tf)) + dt:
        live = t < Tf
        V = np.where(live, Vf, 1.0)
        s = np.minimum(1.0, p['Ilim'] / np.maximum(irms, 1e-9))
        iref = (E * np.exp(1j * d) - V) / (1j * (Xs + s * Xg))
        pe = np.real((V + 1j * Xg * s * iref) * np.conj(iref))
        ddf = p['f0'] / (2 * p['H']) * (pm - pe - p['kDamper'] * (df - dfl))
        nd = d + 2 * np.pi * df * dt; ndf = np.clip(df + ddf * dt, -5, 5)
        ndfl = dfl + p['wd'] * (df - dfl) * dt
        npm = np.clip(pm + p['wd'] * (P0 + np.clip(-p['kDroop'] * df, -1, 1) - pm) * dt, -p['pmmax'], p['pmmax'])
        nirms = irms + p['wa'] * (np.abs(iref) - irms) * dt
        d, df, dfl, pm, irms = (np.where(live, a, b) for a, b in ((nd, d), (ndf, df), (ndfl, dfl), (npm, pm), (nirms, irms)))
        t += dt
    return d, df


def certify_classical(P0, Xg, Vf, Tf, p=DEF):
    P0, Xg, Vf, Tf = np.broadcast_arrays(*map(np.asarray, (P0, Xg, Vf, Tf)))
    X = p['Xs'] + Xg; E = p['E']; M = p['H'] / (np.pi * p['f0'])
    feas = np.abs(P0 * X / E) < 1
    ds = np.arcsin(np.clip(P0 * X / E, -1, 1)); du = np.pi - ds
    W = lambda d, w: 0.5 * M * w**2 - P0 * d - (E / X) * np.cos(d)
    d, df = clearing_state(P0, Xg, Vf, Tf, p)
    # the energy argument only holds inside the basin: the angle at clearing must be below the unstable point
    # (W has a -P0*delta term, so a state that already slipped during the fault would otherwise look low-energy)
    in_basin = (d < du) & (d > -np.pi - ds)
    return feas & in_basin & (W(d, 2 * np.pi * df) < W(du, 0.0))


if __name__ == "__main__":
    import sys, pathlib
    from pscad_check import OPENIBR, pscad_params, to_model
    sets = {"C defaults": (DEF, np.array([0.0, 0.1, 0.3, 0.5, 0.8]))}
    for n in ("OpenIBR_BESS", "OpenIBR_PV_GFM", "OpenIBR_SST"):
        sets[n] = (to_model(pscad_params(OPENIBR / f"{n}.pscx"))[0], 1 / np.array([15, 5, 3, 1.5, 1.2]))
    for name, (p, Xgs) in sets.items():
        G = np.meshgrid(np.array([0.5, 0.8, 1.0]), Xgs, np.linspace(0, 0.8, 9), np.array([0.05, 0.1, 0.15, 0.2, 0.3, 0.5]), indexing="ij")
        ok, _ = simulate(*G, p=p); c = certify_classical(*G, p=p)
        print(f"{name:16s} v2 ride-through {int(ok.sum())}/{ok.size}  certified {int(c.sum())}  certified-but-failed {int((c & ~ok).sum())}  conservative {int((~c & ok).sum())}")
