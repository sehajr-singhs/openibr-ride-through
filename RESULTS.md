# RESULTS

## CORRECTION (Dec 24): the "classical certificate is unsafe" result is retracted

Two mistakes of mine, found by checking against OpenIBR's own controller code in EMT:

1. **Wrong rotor power in the reduced model (`openibr_smib.py`, v1).** `machine_model_A.c` computes the rotor's electrical
   power as `power_analyzer(v_ac, i_ref)`, from the machine's own current reference BEFORE `current_limiting_A` scales
   it. v1 scaled the rotor's power by the limiter. `openibr_smib_v2.py` fixes it.
2. **No basin check in the certificate.** The energy test never required the clearing angle to be below the unstable
   equilibrium; with low inertia and long faults the rotor had already slipped during the fault and the `-P0*delta`
   term made that state look low-energy. Fixed in `openibr_smib_v2.certify_classical`.

After both fixes:

| settings | v2 ride-through | certified | certified but failed |
|---|---|---|---|
| C-library defaults | 746 / 810 | 737 | **0** |
| BESS plant | 781 / 810 | 734 | **0** |
| PV_GFM plant | 568 / 810 | 540 | **0** |
| SST plant | 637 / 810 | 620 | **0** |

EMT check (`emt/`): OpenIBR's controller DLL run in OpenIBR's own `ieee_cigre_dll` test harness (80 kHz converter +
network), with a small env-variable patch (`emt/openibr_harness_env.patch`) for scripted sweeps. Default DLL settings
(H 2.5, D 2, kDroop 1, Xs 0.3, I_limit 1.6), grid EMF sag to 0 / 0.3 / 0.5 pu for 0.1 to 0.5 s, P 0.5 / 0.8 / 1.0, SCR
5 / 3 / 2: **all 108 ride through** (largest swing 73 deg). v2 agrees on 106 / 108 (v1: 94). PV_GFM-plant settings:
the 26 EMT pole slips were all cases that slipped during the fault (the basin bug), and they still slip with the
limit raised to 10 pu, so the limiter is not involved. BESS-plant settings mapped this way (Xs = 0.1) are unstable in
the harness with no fault at SCR 15 and 5, so that mapping is not a valid plant model and those runs are discarded.

Everything below this section is the original log, kept for the record; its "unsound" counts and the limiter
explanation are wrong. `limiter_cert.py` was built on the wrong model and is obsolete. `small_signal.py` (OpenIBR #24)
is unaffected: it is a linearization with no limiter or certificate involved.

---

# Results so far (Dec 22, 2026)

Model: a reduced phasor version of OpenIBR's `machine_model_A` (virtual rotor, damper with washout, droop governor,
RMS current limiter with estimator lag) against an infinite bus, rebuilt from OpenIBR's C code with its default
parameters (H = 2.5 s, D = 2, Xs = 0.3 pu, Ilim = 1.5 pu). Simplifications: quasi-static network, balanced faults,
no stator resistance, no peak limiter, constant exciter voltage.

Sweep: 810 faults = loading P0 in {0.5, 0.8, 1.0} pu x grid reactance Xg in {0, 0.1, 0.3, 0.5, 0.8} pu x retained
voltage 0 to 0.8 pu x duration 0.05 to 0.5 s.

1. 714 of 810 ride through. The longest fault survived falls from 0.5 s to 0.15 s as the grid weakens and loading
   rises; at P0 = 1.0, Xg = 0.8 there is no stable operating point.
2. The classical transient-energy (Lyapunov) certificate certifies 737, and **25 of those actually lose synchronism**
   (a real pole slip after the fault clears, confirmed out to 10 s and at half the time step). All 25 are long, deep
   faults at P0 = 0.8 to 1.0.
3. Ablation: with the current limit removed the classical certificate makes **0** false certifications; making the
   damper a plain damper (no washout) leaves 11. The false guarantees come from the current limiter (and partly the
   damper washout), which the classical energy function does not model.

Meaning: the standard textbook certificate is not safe to use on a real grid-forming controller with current
limiting. A sound certificate has to include the limiter modes and the RMS estimator's lag. That is the next step.

## Step toward the PSCAD check: the shipped PSCAD settings and test profiles (Dec 23)

`pscad_check.py` reads the controller settings straight out of OpenIBR's PSCAD plant files and plays in the
IEEE 2800 / ERCOT NOGRR245 profiles that ship with them. This is still the reduced phasor model, not EMT.

Settings found in the .pscx files (mapping VSM_H to H, VSM_Kdamp to kDamper, VSM_Kdroop to kDroop, VSM_L to Xs,
Imax_pu to Ilim, SCR to Xg = 1/SCR is my assumption):

| plant | H | kDamp | kDroop | L | Imax | SCR |
|---|---|---|---|---|---|---|
| BESS | 1 | 1 | 0.33 | 0.1 | 1.3 | 15 |
| PV_GFM | 0.5 | 0.5 | 0 | 0.34 | 1.3 | 15 |
| PV_GFM_Plus | 1 | 1 | 0.33 | 0.1 | 1.3 | 15 |
| SST | 1 | 1 | 0.33 | 0.34 | 1.5 | 15 |

Same 810-case sweep, SCR in {15, 5, 3, 1.5, 1.2} (the steps in profile_SCR.txt):

| plant | ride-through | certified | certified but FAILED | conservative |
|---|---|---|---|---|
| BESS | 607 | 753 | 146 | 0 |
| PV_GFM | 430 | 613 | 187 | 4 |
| PV_GFM_Plus | 607 | 753 | 146 | 0 |
| SST | 581 | 644 | 72 | 9 |

So with the shipped settings the classical certificate is wrong far more often (72 to 187 unsound cases, against
25 with the C-library defaults). Lower inertia and the tighter 1.3 pu limit make it worse.

Profiles: in the reduced model every plant slips a pole under profile_LVRT, 2800_LVRT_PVGR and 2800_LVRT_PVGR2
at P0 = 1.0 and 0.5, and rides through 2800_HVRT. Part of this is plain physics: during a sag to V with the current
capped at Ilim, the plant can deliver at most about V x Ilim (0.7 x 1.3 = 0.91 pu < 1.0), so a constant power
request has no synchronous operating point until it is curtailed. Heron's PSCAD plants presumably pass these
tests, so the plant has something this model lacks (active power curtailment in the plant controller is the
likely candidate). That gap is exactly the first thing to ask Heron or check in PSCAD.

Checked and ruled out: machine_model_A also has a synchronizer (kpSync 20, kFastSync 200) that this model omits.
It only engages when the conditioned voltage falls below 0.2 pu, and that voltage can only fall at 0.02 pu/s
(VConditionedDownRateLimit), so it needs about 40 s of sag to engage. It is a blackstart / extended-LVRT
feature and does not touch any fault here (all under 30 s). The 25 / 72 to 187 counts stand.

Figures (`figures.py`, all real runs): fig1 inertia, fig2 damping, fig3 ride-through envelope (BESS settings),
fig4 the certificate's safe region against a limiter-driven pole slip, fig5 the LVRT profile.

## Limiter-aware certificate, v0 (Dec 23)

`limiter_cert.py`: build the energy function with the restoring power the limiter allows, s * E/X, and require a
post-fault equilibrium to exist at that reduced power. `s_clear` uses the limiter scale at clearing; `s_worst` also
covers the current jump right after clearing (s from max(irms, |I| at V = 1)).

| settings | classical unsound | s_clear unsound | s_worst unsound | missed (all three) |
|---|---|---|---|---|
| C defaults | 25 | 20 | 4 | 2 |
| BESS | 146 | 122 | 31 | 0 |
| PV_GFM | 187 | 162 | 75 | 4 |
| SST | 72 | 70 | 11 | 9 |

s_worst removes 70 to 84% of the false passes and costs nothing in missed ride-throughs. It is still not sound
(4 to 75 left), which is expected: s keeps changing after clearing and the governor and washout states are not in
the function. v1 has to carry irms (and the washout state) as certificate states, i.e. a hybrid-mode Lyapunov
function, and be verified by a sound solver rather than this sweep.
