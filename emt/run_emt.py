"""Run OpenIBR's own controller DLL in its C test harness (80 kHz converter + network) on a grid-EMF sag,
and report whether the virtual rotor slips a pole. Needs the env-driven harness patch (branch emt-sweep of a local
OpenIBR clone) and gcc. Angle vs grid = 2*pi * integral (fRotor - 60) dt."""
import os, subprocess, sys, pathlib, numpy as np
OPENIBR = pathlib.Path.home() / "OpenIBR" / "ieee_cigre_dll"
EXE, DLL = OPENIBR / "build" / "test_harness.exe", OPENIBR / "build" / "GFM_Battery_OpenIBR.dll"
OUT = pathlib.Path(os.environ.get("HF_OUT", pathlib.Path(__file__).parent / "runs")); OUT.mkdir(exist_ok=True)

def read(base):
    cfg = open(f"{base}.cfg").read().splitlines()
    na = int(cfg[1].split(",")[1].rstrip("A")); ch = [l.split(",") for l in cfg[2:2 + na]]
    d = np.fromfile(f"{base}.dat", dtype=np.dtype([("n", "<u4"), ("t", "<u4"), ("a", "<i2", (na,))]))
    names = [c[1] for c in ch]
    get = lambda nm: d["a"][:, names.index(nm)] * float(ch[names.index(nm)][5]) + float(ch[names.index(nm)][6])
    return np.arange(len(d)) / 80000.0, get

def run(P, SCR, VF, TF, T0=2.0, T=None, tag=None):
    T = T or T0 + TF + 4.0
    tag = tag or f"P{P}_S{SCR}_V{VF}_T{TF}"
    env = dict(os.environ, HF_SWEEP="1", HF_P=str(P), HF_SCR=str(SCR), HF_VF=str(VF), HF_TF=str(TF), HF_T0=str(T0), HF_T=str(T))
    env["PATH"] = r"C:\msys64\ucrt64\bin;" + env["PATH"]
    base = OUT / tag
    subprocess.run([str(EXE), str(DLL), str(base)], env=env, check=True, capture_output=True)
    t, get = read(base)
    f = get("machineModel_OUT.fRotor"); ok = get("acChecks_OUT.acOk")
    dt = t[1] - t[0]; ang = 2 * np.pi * np.cumsum(f - 60.0) * dt
    pre = ang[(t > T0 - 0.3) & (t < T0)].mean()
    post = t >= T0
    swing = np.abs(ang[post] - pre).max()
    end = ang[t > T - 0.5]
    settled = abs(f[t > T - 0.5].mean() - 60.0) < 0.05 and np.ptp(end) < 0.05
    res = dict(P=P, SCR=SCR, VF=VF, TF=TF, max_swing_deg=float(np.degrees(swing)), final_shift_deg=float(np.degrees(end.mean() - pre)),
               f_min=float(f[post].min()), f_max=float(f[post].max()), settled=bool(settled), acOk_min=float(ok[post].min()),
               slipped=bool(swing > np.pi))
    for e in (".cfg", ".dat"):
        os.remove(f"{base}{e}")
    return res

if __name__ == "__main__":
    P, SCR, VF, TF = map(float, sys.argv[1:5])
    print(run(P, SCR, VF, TF))
