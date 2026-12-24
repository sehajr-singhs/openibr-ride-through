"""Figures for the Holdfast whitepaper and site. Every curve is a real run of holdfast_sim / openibr_smib.
Output: figures/*.png (and .svg)."""
import pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from openibr_smib import DEF, simulate
from energy_cert import certify, fault_state
from holdfast_sim import run, fault, profile
from pscad_check import OPENIBR, pscad_params, to_model

OUT = pathlib.Path(__file__).parent / "figures"; OUT.mkdir(exist_ok=True)
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
SEQ = ["#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]        # one hue, light -> dark (magnitude)
CAT = ["#257de0", "#f47230", "#00b894"]                    # validated slots 1-3
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID,
                     "grid.linewidth": 0.8, "axes.spines.top": False, "axes.spines.right": False,
                     "lines.linewidth": 2, "legend.frameon": False, "figure.dpi": 150})


def save(fig, name):
    fig.tight_layout()
    fig.savefig(OUT / f"{name}.png", facecolor="white"); fig.savefig(OUT / f"{name}.svg", facecolor="white")
    plt.close(fig); print("wrote", name)


def sweep_param(key, values, label, name, title):
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
    for v, c in zip(values, SEQ):
        p = dict(DEF); p[key] = v
        o = run(0.8, 0.1, fault(0.3, 0.5, 0.1), p=p, T=4.0)
        ax[0].plot(o["t"], o["df"], color=c, label=f"{label} = {v}")
        ax[1].plot(o["t"], np.degrees(o["delta"]), color=c)
    ax[0].set(xlabel="time [s]", ylabel="rotor frequency deviation [Hz]")
    ax[1].set(xlabel="time [s]", ylabel="virtual rotor angle [deg]")
    ax[0].legend(loc="upper right", fontsize=8, ncol=2); fig.suptitle(title, x=0.01, ha="left", color=INK)
    save(fig, name)


if __name__ == "__main__":
    # 1, 2: simulated rotational inertia and damping (OpenIBR machine_model_A, 100 ms fault to 0.3 pu)
    sweep_param("H", [0.5, 1.0, 2.5, 5.0], "H [s]", "fig1_inertia",
                "Virtual inertia H: more inertia, slower frequency swing (P0 = 0.8, 100 ms fault to 0.3 pu)")
    sweep_param("kDamper", [0.0, 0.5, 2.0, 4.0], "kDamper", "fig2_damping",
                "Virtual damper: oscillations die out faster as kDamper rises (same fault, H = 2.5 s)")

    # 3: ride-through envelope for the shipped BESS plant parameters
    p, _ = to_model(pscad_params(OPENIBR / "OpenIBR_BESS.pscx"))
    SCRs = np.array([15, 5, 3, 1.5, 1.2]); Vfs = np.linspace(0, 0.8, 9)
    Tfs = np.array([0.05, 0.1, 0.15, 0.2, 0.3, 0.5])
    G = np.meshgrid(np.array([0.8]), 1 / SCRs, Vfs, Tfs, indexing="ij")
    ok, _ = simulate(*G, p=p)
    env = np.zeros((SCRs.size, Vfs.size))
    for j in range(SCRs.size):
        for a in range(Vfs.size):
            s = Tfs[ok[0, j, a]]; env[j, a] = s.max() if s.size else 0.0
    fig, ax = plt.subplots(figsize=(7.5, 3.4))
    im = ax.imshow(env, cmap=matplotlib.colors.LinearSegmentedColormap.from_list("b", ["#f4f8fd", "#0e3d7e"]),
                   aspect="auto", origin="upper", vmin=0, vmax=0.5)
    for j in range(SCRs.size):
        for a in range(Vfs.size):
            ax.text(a, j, f"{env[j, a]:.2f}" if env[j, a] else "x", ha="center", va="center", fontsize=8,
                    color="white" if env[j, a] > 0.25 else INK)
    ax.set_xticks(range(Vfs.size), [f"{v:.1f}" for v in Vfs]); ax.set_yticks(range(SCRs.size), [str(s) for s in SCRs])
    ax.set(xlabel="voltage during fault [pu]", ylabel="short-circuit ratio")
    ax.grid(False); fig.colorbar(im, label="longest fault survived [s]")
    ax.set_title("Ride-through envelope, OpenIBR BESS settings, P0 = 0.8", loc="left", color=INK)
    save(fig, "fig3_envelope")

    # 4: the classical certificate certifies a case that slips a pole; the limiter is why
    P0, Xg, Vf, Tf = 1.0, 0.1, 0.0, 0.3
    cases = [(P0, Xg, Vf, Tf)]
    G = np.meshgrid(np.array([0.5, 0.8, 1.0]), np.array([0, 0.1, 0.3, 0.5, 0.8]), np.linspace(0, 0.8, 9),
                    np.array([0.05, 0.1, 0.15, 0.2, 0.3, 0.5]), indexing="ij")
    okd, _ = simulate(*G); cd = certify(*G)
    bad = np.argwhere(cd & ~okd)
    i, j, a, b = bad[len(bad) // 2]
    P0, Xg, Vf, Tf = G[0][i, j, a, b], G[1][i, j, a, b], G[2][i, j, a, b], G[3][i, j, a, b]
    X = DEF["Xs"] + Xg; M = DEF["H"] / (np.pi * DEF["f0"]); ds = np.arcsin(P0 * X); du = np.pi - ds
    W = lambda d, w: 0.5 * M * w**2 - P0 * d - (1 / X) * np.cos(d)
    dd, ww = np.meshgrid(np.linspace(-1, 4, 300), np.linspace(-40, 40, 300))
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    ax.contourf(dd, ww, W(dd, ww), levels=[-1e9, W(du, 0)], colors=["#eaf2fc"])
    ax.contour(dd, ww, W(dd, ww), levels=[W(du, 0)], colors=[SEQ[2]], linewidths=1.2)
    lim = run(P0, Xg, fault(Vf, 0.5, Tf), T=6.0)
    nol_p = dict(DEF); nol_p["Ilim"] = 99.0
    nol = run(P0, Xg, fault(Vf, 0.5, Tf), p=nol_p, T=6.0)
    for o, c, lab in ((lim, CAT[1], "with OpenIBR current limiter: slips a pole"),
                      (nol, CAT[0], "same fault, limiter removed: recovers")):
        m = np.abs(o["delta"]) < 4
        ax.plot(o["delta"][m], 2 * np.pi * o["df"][m], color=c, label=lab)
    ax.plot([ds], [0], "o", color=INK, ms=6); ax.annotate("stable point", (ds, 0), (ds - 0.2, -8), color=INK2)
    ax.plot([du], [0], "x", color=INK, ms=8, mew=2); ax.annotate("unstable point", (du, 0), (du - 0.3, 30), color=INK2)
    ax.set(xlabel="rotor angle delta [rad]", ylabel="rotor speed omega [rad/s]", xlim=(-1, 4), ylim=(-40, 40))
    ax.legend(loc="upper left")
    ax.set_title(f"Shaded: region the classical certificate calls safe. P0={P0}, Xg={Xg}, Vf={Vf:.1f}, Tf={Tf} s",
                 loc="left", color=INK, fontsize=9)
    save(fig, "fig4_certificate_unsound")

    # 5: IEEE 2800 / ERCOT LVRT profile, BESS settings
    Vfun, _, _ = profile(OPENIBR / "IEEE2800_TestProfiles" / "2800_LVRT_PVGR2.txt")
    pb, Xgb = to_model(pscad_params(OPENIBR / "OpenIBR_BESS.pscx"))
    fig, ax = plt.subplots(3, 1, figsize=(8, 6), sharex=True)
    for P0, c in ((0.5, CAT[0]), (1.0, CAT[1])):
        o = run(P0, Xgb, Vfun, p=pb, T=8.0, dt=1e-3)
        m = o["t"] <= (o["slip_t"] or 99) + 0.05
        ax[1].plot(o["t"][m] - 0.5, np.degrees(o["delta"][m]), color=c, label=f"P0 = {P0}")
        ax[2].plot(o["t"][m] - 0.5, o["df"][m], color=c)
    ax[0].plot(o["t"] - 0.5, o["V"], color=INK2)
    ax[1].axhline(180, color=INK2, lw=1, ls="--"); ax[1].text(6.3, 165, "pole slip", color=INK2, fontsize=8)
    ax[0].set(ylabel="grid V [pu]"); ax[1].set(ylabel="angle [deg]"); ax[2].set(ylabel="df [Hz]", xlabel="time [s]")
    ax[1].legend(loc="upper left")
    ax[0].set_title("ERCOT NOGRR245 / IEEE 2800 LVRT profile shipped with OpenIBR, BESS settings (reduced model)",
                    loc="left", color=INK, fontsize=9)
    save(fig, "fig5_lvrt_profile")
