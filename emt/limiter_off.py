import os, json, pathlib
from multiprocessing import Pool
def one(r):
    os.environ.update(HF_H="0.5", HF_D="0.5", HF_KDROOP="0", HF_XS="0.34", HF_ILIM="10")
    from run_emt import run
    o = run(r["P"], r["SCR"], r["VF"], r["TF"], T0=4.0, T=4.0 + r["TF"] + 6.0, tag=f"nolim_{r['P']}_{r['SCR']}_{r['VF']}_{r['TF']}")
    return dict(P=r["P"], SCR=r["SCR"], VF=r["VF"], TF=r["TF"], slipped_lim=True, slipped_nolim=o["slipped"], swing_nolim=o["max_swing_deg"])
if __name__ == "__main__":
    rs = [r for r in json.load(open("plant_check.json")) if r["plant"] == "OpenIBR_PV_GFM" and r["kind"] == "unsound" and r["slipped"]]
    with Pool(4) as p: out = p.map(one, rs)
    json.dump(out, open("pv_limiter_off.json", "w"), indent=1)
    print(f"PV GFM, the {len(out)} certified-but-slipped cases rerun with the current limit raised to 10 pu: still slip {sum(o['slipped_nolim'] for o in out)}")
