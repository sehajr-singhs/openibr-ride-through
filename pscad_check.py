"""Step toward the PSCAD/EMT check: run the reduced model and the classical certificate with the controller
parameters OpenIBR actually ships in its PSCAD plants, and play in the IEEE 2800 / ERCOT test profiles that ship
with those plants.

What this is: the reduced phasor model fed the real PSCAD settings and real test profiles.
What this is NOT: an EMT simulation. PSCAD is commercial and not available here. Every number below is a prediction
of the reduced model that the PSCAD run has to confirm or refute.

Parameter mapping (an assumption, stated on purpose):
  VSM_H -> H, VSM_Kdamp -> kDamper, VSM_Kdroop -> kDroop, VSM_L -> Xs (pu), Imax_pu -> Ilim, SCR -> Xg = 1/SCR.
"""
import re, sys, pathlib
import numpy as np
from openibr_smib import DEF, simulate
from energy_cert import certify
from holdfast_sim import run, profile

OPENIBR = pathlib.Path.home() / "OpenIBR" / "pscad_models"
KEYS = ("VSM_H", "VSM_Kdamp", "VSM_Kdroop", "VSM_L", "VSM_R", "Imax_pu", "SCR")


def pscad_params(pscx):
    txt = pscx.read_text(errors="ignore")
    vals = {}
    for k in KEYS:
        m = re.findall(rf'name="{k}" value="([^"]*)"', txt)
        nums = sorted({v for v in m if v.strip()})
        vals[k] = nums
    return vals


def to_model(v):
    f = lambda k: float(v[k][0])
    p = dict(DEF)
    p.update(H=f("VSM_H"), kDamper=f("VSM_Kdamp"), kDroop=f("VSM_Kdroop"), Xs=f("VSM_L"), Ilim=f("Imax_pu"))
    return p, 1.0 / f("SCR")


if __name__ == "__main__":
    plants = {}
    for name in ("OpenIBR_BESS", "OpenIBR_PV_GFM", "OpenIBR_PV_GFM_Plus", "OpenIBR_SST"):
        v = pscad_params(OPENIBR / f"{name}.pscx")
        print(name, {k: v[k] for k in KEYS})
        if all(len(v[k]) == 1 for k in ("VSM_H", "VSM_Kdamp", "VSM_Kdroop", "VSM_L", "Imax_pu", "SCR")):
            plants[name] = to_model(v)
        else:
            print("  (missing or multiple values; skipped)")

    P0s = np.array([0.5, 0.8, 1.0]); SCRs = np.array([15, 5, 3, 1.5, 1.2])
    Vfs = np.linspace(0.0, 0.8, 9); Tfs = np.array([0.05, 0.1, 0.15, 0.2, 0.3, 0.5])
    print("\nSweep: P0 x SCR(15,5,3,1.5,1.2 from profile_SCR) x Vf x Tf =", P0s.size * SCRs.size * Vfs.size * Tfs.size)
    for name, (p, _) in plants.items():
        G = np.meshgrid(P0s, 1.0 / SCRs, Vfs, Tfs, indexing="ij")
        ok, _ = simulate(*G, p=p)
        cert = certify(*G, p=p)
        print(f"{name}: ride-through {int(ok.sum())}/{ok.size}, certified {int(cert.sum())}, "
              f"certified-but-failed {int((cert & ~ok).sum())}, conservative {int((~cert & ok).sum())}")

    print("\nIEEE 2800 / ERCOT profiles at the plant's own SCR, P0 = 1.0 and 0.5 (reduced model, T = 30 s):")
    for prof in ("profile_LVRT.txt", "2800_LVRT_PVGR.txt", "2800_LVRT_PVGR2.txt", "2800_HVRT.txt"):
        Vfun, tt, vv = profile(OPENIBR / "IEEE2800_TestProfiles" / prof)
        for name, (p, Xg) in plants.items():
            for P0 in (1.0, 0.5):
                o = run(P0, Xg, Vfun, p=p, T=30.0, dt=1e-3)
                tag = "rides through" if o["slip_t"] is None else f"pole slip at t={o['slip_t'] - 0.5:.3f} s"
                print(f"  {prof:22s} {name:22s} P0={P0}: {tag}")
