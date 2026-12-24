"""First limiter-aware certificate (v0): scale the restoring power by the limiter's state at clearing.

After clearing, pe = s * (E/X) sin(delta) with s = min(1, Ilim/irms). The classical check uses s = 1. Here the
energy function is built with the restoring power the limiter actually allows at clearing, s_c, and the check also
requires that a post-fault equilibrium exists at that reduced power (P0 X / (s_c E) < 1). This is a heuristic, not a
proof: s can fall further after clearing if the current rises. The test is whether it removes the false passes and
how much it gives up.
"""
import numpy as np
from openibr_smib import DEF, simulate
from pscad_check import OPENIBR, pscad_params, to_model


def clearing_state(P0, Xg, Vf, Tf, p=DEF, dt=5e-4):
    P0, Xg, Vf, Tf = np.broadcast_arrays(*map(np.asarray, (P0, Xg, Vf, Tf)))
    X = p['Xs'] + Xg; E = p['E']
    d = np.arcsin(np.clip(P0 * X / E, -1, 1)); df = np.zeros_like(d); dfl = np.zeros_like(d)
    pm = P0.astype(float).copy(); irms = np.abs(E * np.exp(1j * d) - 1.0) / X
    t = 0.0
    while t < float(np.max(Tf)) + dt:
        live = t < Tf
        V = np.where(live, Vf, 1.0)
        I = np.abs(E * np.exp(1j * d) - V) / X
        s = np.minimum(1.0, p['Ilim'] / np.maximum(irms, 1e-9))
        pe = s * E * V * np.sin(d) / X
        ddf = p['f0'] / (2 * p['H']) * (pm - pe - p['kDamper'] * (df - dfl))
        nd = d + 2 * np.pi * df * dt; ndf = np.clip(df + ddf * dt, -5, 5)
        ndfl = dfl + p['wd'] * (df - dfl) * dt
        npm = np.clip(pm + p['wd'] * (P0 + np.clip(-p['kDroop'] * df, -1, 1) - pm) * dt, -p['pmmax'], p['pmmax'])
        nirms = irms + p['wa'] * (I - irms) * dt
        d, df, dfl, pm, irms = (np.where(live, a, b) for a, b in ((nd, d), (ndf, df), (ndfl, dfl), (npm, pm), (nirms, irms)))
        t += dt
    # post-clearing current at V = 1 is what the limiter is about to see
    Ipost = np.abs(E * np.exp(1j * d) - 1.0) / X
    return d, df, irms, Ipost


def certify(P0, Xg, Vf, Tf, p=DEF, mode="classical"):
    P0, Xg, Vf, Tf = np.broadcast_arrays(*map(np.asarray, (P0, Xg, Vf, Tf)))
    X = p['Xs'] + Xg; E = p['E']; M = p['H'] / (np.pi * p['f0'])
    d, df, irms, Ipost = clearing_state(P0, Xg, Vf, Tf, p)
    if mode == "classical":
        s = np.ones_like(d)
    elif mode == "s_clear":        # limiter scale at the clearing instant
        s = np.minimum(1.0, p['Ilim'] / np.maximum(irms, 1e-9))
    elif mode == "s_worst":        # also covers the current jump right after clearing
        s = np.minimum(1.0, p['Ilim'] / np.maximum(np.maximum(irms, Ipost), 1e-9))
    Pmax = s * E / X
    feas = P0 < Pmax
    ds = np.arcsin(np.clip(P0 / Pmax, -1, 1)); du = np.pi - ds
    W = lambda dd, w: 0.5 * M * w**2 - P0 * dd - Pmax * np.cos(dd)
    return feas & (W(d, 2 * np.pi * df) < W(du, 0.0))


if __name__ == "__main__":
    sets = {"C defaults": (DEF, np.array([0.0, 0.1, 0.3, 0.5, 0.8]))}
    for n in ("OpenIBR_BESS", "OpenIBR_PV_GFM", "OpenIBR_SST"):
        sets[n] = (to_model(pscad_params(OPENIBR / f"{n}.pscx"))[0], 1 / np.array([15, 5, 3, 1.5, 1.2]))
    print(f"{'settings':16s} {'mode':10s} ride  cert  unsound  missed")
    for name, (p, Xgs) in sets.items():
        G = np.meshgrid(np.array([0.5, 0.8, 1.0]), Xgs, np.linspace(0, 0.8, 9),
                        np.array([0.05, 0.1, 0.15, 0.2, 0.3, 0.5]), indexing="ij")
        ok, _ = simulate(*G, p=p)
        for mode in ("classical", "s_clear", "s_worst"):
            c = certify(*G, p=p, mode=mode)
            print(f"{name:16s} {mode:10s} {int(ok.sum()):4d} {int(c.sum()):5d} {int((c & ~ok).sum()):8d} {int((~c & ok).sum()):7d}")
