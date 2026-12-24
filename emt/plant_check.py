"""EMT check of the cases where the corrected reduced model (v2) says the classical certificate fails,
with the VSM settings read from OpenIBR's PSCAD plants (H, D, kDroop, Xs, Ilim; SCR from profile_SCR)."""
import os, sys, json, pathlib, itertools
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from openibr_smib_v2 import simulate, certify_classical
from pscad_check import OPENIBR, pscad_params, to_model

def one(args):
    name, p, (P, S, V, T) = args
    os.environ.update(HF_H=str(p['H']), HF_D=str(p['kDamper']), HF_KDROOP=str(p['kDroop']), HF_XS=str(p['Xs']), HF_ILIM=str(p['Ilim']))
    from run_emt import run
    try:
        r = run(P, S, V, T, T0=4.0, T=4.0 + T + 6.0, tag=f"{name}_{P}_{S}_{V}_{T}")
    except Exception as e:
        r = dict(error=str(e))
    r.update(plant=name, P=P, SCR=S, VF=V, TF=T)
    return r

if __name__ == "__main__":
    jobs, meta = [], {}
    for name in ("OpenIBR_BESS", "OpenIBR_PV_GFM"):
        p, _ = to_model(pscad_params(OPENIBR / f"{name}.pscx"))
        SCRs = np.array([15, 5, 3, 1.5, 1.2]); Ps = np.array([0.5, 0.8, 1.0]); Vs = np.linspace(0, 0.8, 9); Ts = np.array([0.05, 0.1, 0.15, 0.2, 0.3, 0.5])
        G = np.meshgrid(Ps, 1 / SCRs, Vs, Ts, indexing="ij")
        ok, _ = simulate(*G, p=p); c = certify_classical(*G, p=p)
        idx = np.argwhere(c & ~ok)
        # also a few cases the v2 model says ride through, as controls
        ctrl = np.argwhere(c & ok)[::60]
        for kind, ids in (("unsound", idx), ("control", ctrl)):
            for i, j, a, b in ids:
                case = (float(Ps[i]), float(SCRs[j]), float(round(Vs[a], 2)), float(Ts[b]))
                jobs.append((name, p, case)); meta[(name,) + case] = kind
    print("EMT runs:", len(jobs))
    with Pool(4) as pool:
        res = pool.map(one, jobs)
    for r in res:
        r["kind"] = meta[(r["plant"], r["P"], r["SCR"], r["VF"], r["TF"])]
    json.dump(res, open(pathlib.Path(__file__).parent / "plant_check.json", "w"), indent=1)
    for kind in ("unsound", "control"):
        for name in ("OpenIBR_BESS", "OpenIBR_PV_GFM"):
            rs = [r for r in res if r["kind"] == kind and r["plant"] == name and "error" not in r]
            fail = [r for r in rs if r["slipped"] or not r["settled"]]
            print(f"{name:16s} {kind:8s}: {len(rs)} run, EMT failed {len(fail)} (slipped {sum(r['slipped'] for r in rs)}, not settled {sum((not r['settled']) and not r['slipped'] for r in rs)})")
    errs = [r for r in res if "error" in r]
    print("errors", len(errs))
