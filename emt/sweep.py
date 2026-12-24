"""EMT (OpenIBR DLL in its own harness) vs reduced model vs classical certificate, same cases."""
import json, itertools, pathlib, sys
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from run_emt import run
from openibr_smib import DEF, simulate
from energy_cert import certify

P_ = [0.5, 0.8, 1.0]; SCR_ = [5.0, 3.0, 2.0]; VF_ = [0.0, 0.3, 0.5]; TF_ = [0.1, 0.2, 0.3, 0.5]
p = dict(DEF); p["Ilim"] = 1.6        # harness DLL: I_LIMIT_PU 1.6, H 2.5, D 2, kDroop 1, Xs 0.3

def one(c):
    P, S, V, T = c
    try:
        return run(P, S, V, T, T0=4.0, T=4.0 + T + 5.0)
    except Exception as e:
        return dict(P=P, SCR=S, VF=V, TF=T, error=str(e))

if __name__ == "__main__":
    cases = list(itertools.product(P_, SCR_, VF_, TF_))
    with Pool(4) as pool:
        emt = pool.map(one, cases)
    P, X, V, T = (np.array(a) for a in zip(*[(c[0], 1 / c[1], c[2], c[3]) for c in cases]))
    ok_red, _ = simulate(P, X, V, T, p=p, T=8.0)
    cert = certify(P, X, V, T, p=p)
    rows = []
    for e, r, c in zip(emt, ok_red, cert):
        e.update(reduced_ok=bool(r), classical_cert=bool(c)); rows.append(e)
    out = pathlib.Path(__file__).parent / "emt_vs_reduced.json"
    json.dump(rows, open(out, "w"), indent=1)
    good = [r for r in rows if "error" not in r]
    emt_ok = np.array([not r["slipped"] and r["settled"] for r in good]); red = np.array([r["reduced_ok"] for r in good]); ce = np.array([r["classical_cert"] for r in good])
    print(f"cases {len(rows)}, errors {len(rows) - len(good)}")
    print(f"EMT ride-through {emt_ok.sum()}, reduced-model ride-through {red.sum()}, agree {np.sum(emt_ok == red)}")
    print(f"classical certificate: certified {ce.sum()}, certified but EMT failed {np.sum(ce & ~emt_ok)}, EMT ok but not certified {np.sum(~ce & emt_ok)}")
    for r in good:
        eo = not r["slipped"] and r["settled"]
        if eo != r["reduced_ok"] or (r["classical_cert"] and not eo):
            print(f"  P={r['P']} SCR={r['SCR']} VF={r['VF']} TF={r['TF']}: EMT {'ok' if eo else 'FAIL'} (swing {r['max_swing_deg']:.0f} deg, settled {r['settled']}), reduced {'ok' if r['reduced_ok'] else 'FAIL'}, classical cert {r['classical_cert']}")
