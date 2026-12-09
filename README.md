# Electrothermal Power MOSFET Workflow for eSim

An electrothermal simulation package for [eSim](https://esim.fossee.in/) and
ngspice 47. It models a power MOSFET whose electrical behaviour and junction
temperature are coupled. The aim is to predict self-heating, switching loss and
thermal shutdown in an ordinary eSim schematic.

Developed during the FOSSEE eSim Semester-Long Internship (IIT Bombay, Autumn 2026).
The mentor accepted the R3 package.

## What it contains

| Part | Description |
|---|---|
| `models/irfp240_revision3.lib` | IRFP240 (200 V, 20 A) model using the ngspice VDMOS model with thermal nodes. Its parameters are fitted to curves digitized from the Vishay datasheet; no manufacturer SPICE model is used. |
| `models/irfp240_revision3.lib`, subcircuit `IRFP240_R3_THERMAL` | 5-stage RC thermal ladder fitted to the datasheet junction-to-case Zth curve |
| `models/thermal.lib` | Reusable thermal blocks (RC stage, heatsink, two-node package). 1 V = 1 °C, 1 A = 1 W |
| `esim/self_heating_n`, `esim/self_heating_p` | Five-pin (D, G, S, TJ, TC) N and P demonstration devices: a gate pulse heats the junction, which then cools |
| `esim/cold`, `esim/hot` | 100 V buck converter with the IRFP240, a freewheel device, soft-start and a hysteretic thermal shutdown. `hot` starts preheated to show shutdown and restart. |
| `esim_extension/` | Optional conversion extension. Projects carrying an `esim_thermal_controls.json` profile keep their initial conditions, solver options and saved signals through eSim's KiCad-to-ngspice conversion. Other projects are unaffected, and installed eSim sources are not modified. |
| `scripts/` | Portable measurement suite: DC output curves, double-pulse switching with timestep refinement, and body-diode reverse recovery |
| `reference/` | Digitized datasheet curves with pixel uncertainty, the train/holdout split, and acceptance limits fixed before fitting |
| `evidence/` | Benchmark report and measurement results |

## Model fitting

Thirteen curves from seven datasheet figures were digitized manually:
- transfer curves at 25 and 150 °C
- output curves
- normalized R<sub>DS(on)</sub>
- capacitances
- body diode
- gate charge
- single-pulse Z<sub>th</sub>

The pixel uncertainty is recorded for each point. Fit-quality limits were set
before fitting, and every third point of each fitted curve is held out. Revision 3
refits nine channel and temperature coefficients, and adds the 5 V output curve to
calibration, so that curve is a calibration check rather than a blind test.

| Check | Limit | Result |
|---|---|---|
| 5 V output curve, RMS / max relative error | 15% / 30% | 6.0% / 8.8% |
| 6 V output curve (not used in fitting), RMS / max | 15% / 30% | 6.6% / 14.1% |
| Gate charge to 10 V | 20% | 44.6 nC vs 46.9 nC (5.0%) |

## Results

**Reduced-order junction-temperature predictor.** A full transient simulation
of a switching converter is slow. A predictor that adds the mean temperature
rise and a precomputed switching-ripple term matches the detailed simulation in
all five benchmark cases, including a held-out case. Using the mean alone does
not meet the limit.

| Case | Reference peak T<sub>j</sub> | Mean-only error | Mean + ripple error | Limit |
|---|---:|---:|---:|---:|
| cold 12 A | 28.18 °C | 1.87 °C | 0.0003 °C | 1.0 °C |
| cold 18 A | 30.69 °C | 3.03 °C | 0.0037 °C | 1.0 °C |
| warm 18 A | 72.28 °C | 3.45 °C | 0.0025 °C | 2.36 °C |
| warm 9 A (holdout) | 38.00 °C | 1.46 °C | 0.149 °C | 1.0 °C |
| warm 18 A, 40 °C ambient | 91.04 °C | 3.46 °C | 0.0024 °C | 2.55 °C |

Each query takes 0.24 s, against a median of 27.5 s for the detailed simulation:
115× faster on the recorded Windows host. The one-time setup costs 102 s, so the
predictor pays off after about four queries. The benchmark passes 284/284 checks
over 45 simulations; see `evidence/thermal_benchmark_report.md`.

**Thermal protection.** In the `hot` example the converter shuts down when the
sensed temperature reaches 95.0 °C and restarts at 75.0 °C.

## Reproducing

Requirements: Python 3 with NumPy and Matplotlib, and the ngspice **47** console
executable (`ngspice_con.exe` on Windows).

```sh
python3 scripts/run_r3_release_measurements.py --suite all \
        --ngspice /path/to/ngspice47 --output runs/my_run    # 32 checks
ngspice -b esim/hot/hot.cir.out                             # protection example
```

| Run | Platform | Result |
|---|---|---|
| Portable measurement suite | Windows, official ngspice 47 build | 32/32 pass |
| Portable measurement suite | Linux, ngspice 47 built from source | 32/32 pass. DC fit values identical; switching values within 0.03% of Windows |
| Example netlists (`self_heating_n/p`, `cold`, `hot`) | Linux, ngspice 47 | Simulate without errors; protection thresholds as designed |
| eSim conversion extension | eSim 2.6 on Windows, offscreen Qt | 25/25 writer checks, 23/23 Convert-button checks |

### Using it in eSim

Open `esim/cold/cold.proj` or `esim/hot/hot.proj`. For each subcircuit, select
its directory under `subcircuit_libraries`, then convert. Analysis settings:
transient, start 0, step 100 ns and stop 4 ms (cold); step 50 ns and stop 60 ms
(hot). Use the conversion extension so the thermal initialization is kept:
- Windows: run `Launch_eSim_Thermal_Profiles.ps1`.
- Linux: run `python3 scripts/launch_esim_thermal_profiles.py --esim-root /path/to/eSim`.

## Limitations

- This is a model-to-model study. Temperatures are lumped junction and case
  values; hotspots, avalanche, destructive limits and device-to-device spread are
  not modelled.
- Switching and reverse-recovery parasitics are assumed values; there is no
  hardware calibration.
- The P-channel demo device is a synthetic interface fixture. Only the IRFP240 is
  calibrated.
- eSim GUI conversion was qualified on Windows; the Linux GUI is not yet qualified.

## Licence and sources

GPL-3.0, matching eSim. The datasheet curves are digitized from Vishay document
91210 (rev. C, 2021); the PDF itself is not included. The VDMOS equations come
from ngspice. See `NOTICES.md`.
