# holdfast-gfm

Certified fault ride-through for grid-forming inverters, built on Heron Power's open
[OpenIBR](https://github.com/HeronPower/OpenIBR) controller.

Status: research code. Everything here is a reduced phasor model, not an EMT simulation.

## What's here

| file | what it does |
|---|---|
| `openibr_smib.py` | reduced phasor model of OpenIBR `machine_model_A` against a Thevenin grid (rotor, washout damper, droop governor, RMS current limiter with estimator lag), vectorized fault sweep |
| `holdfast_sim.py` | trace-level version with time-varying grid voltage, for test profiles |
| `energy_cert.py` | the classical transient-energy certificate, tested against the full model |
| `pscad_check.py` | reads the VSM settings from OpenIBR's PSCAD plant files and plays in its IEEE 2800 / ERCOT test profiles |
| `openibr_smib_v2.py` | corrected reduced model (rotor power before the limiter) and the classical certificate with the basin check |
| `small_signal.py` | four-state linearization of the mechanical loop vs the tuning guide |
| `emt/` | EMT sweeps with OpenIBR's controller DLL in OpenIBR's own test harness (`openibr_harness_env.patch`) |
| `limiter_cert.py` | obsolete (built on the wrong v1 model) |
| `figures.py` | all figures in `figures/` |
| `RESULTS.md` | every number, with what was checked and what wasn't |

## Main result so far

An earlier version of this repo claimed that the classical energy certificate is unsafe on OpenIBR because of the
current limiter. **That was wrong** and is retracted: it came from a modeling mistake (the rotor's power is taken before
the limiter in OpenIBR) and a missing basin check. See the correction at the top of `RESULTS.md` and
[OpenIBR #23](https://github.com/HeronPower/OpenIBR/issues/23).

What holds up:
- Checked against OpenIBR's own controller in its own EMT test harness, the classical certificate (with the basin
  check) made no false certifications, and the corrected reduced model (`openibr_smib_v2.py`) matches EMT on 106 of 108 faults.
- `small_signal.py`: with the damper washout included, raising the damper gain past about 2 pu/Hz lowers the damping
  of a slow mode ([OpenIBR #24](https://github.com/HeronPower/OpenIBR/issues/24)).

## Run

```
pip install numpy matplotlib
python openibr_smib.py      # sweep
python energy_cert.py       # classical certificate test
python pscad_check.py       # needs a clone of OpenIBR at ~/OpenIBR
python openibr_smib_v2.py   # corrected model + certificate
python small_signal.py
```

MIT license. Sehaj Randhir Singh.
