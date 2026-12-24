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
| `limiter_cert.py` | first limiter-aware certificate (v0) |
| `figures.py` | all figures in `figures/` |
| `RESULTS.md` | every number, with what was checked and what wasn't |

## Main result so far

Over 810 balanced faults, the classical energy certificate calls faults safe that then lose synchronism:
25 with the OpenIBR C-library defaults, 72 to 187 with the settings in OpenIBR's four PSCAD plants. Removing the
current limit takes it to zero. The v0 limiter-aware certificate cuts those false passes by 70 to 84% without
rejecting any case that rides through, but it is not sound yet. Discussion: [OpenIBR #23](https://github.com/HeronPower/OpenIBR/issues/23).

## Run

```
pip install numpy matplotlib
python openibr_smib.py      # sweep
python energy_cert.py       # classical certificate test
python pscad_check.py       # needs a clone of OpenIBR at ~/OpenIBR
python limiter_cert.py
```

MIT license. Sehaj Randhir Singh.
