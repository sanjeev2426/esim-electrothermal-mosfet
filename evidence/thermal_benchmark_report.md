# R3 automatic conversion and peak/performance qualification

The automatic conversion writer passes 25/25 checks. The complete installed Qt Convert-button path passes 23/23, including cold/hot projects, all 43 device connections, all five unchanged R3 subcircuits, exact initialization/control tails, repeated conversion, project reopening and rejection of conflicting GUI analysis settings. This is an offscreen Qt integration test; earlier Windows desktop evidence remains separately identified. Semantically identical accepted decks and unchanged libraries justify reuse of their previously qualified simulations. No long cold/protection simulation was repeated for this extension.

R3 now passes 284/284 benchmark checks across 45 qualifying native simulations. All five cases satisfy the original greater-of-1-°C-or-5%-of-reference-rise peak target. The corrected method is **mean plus switching ripple**; mean-only predictions still fail. Full saved native traces, the rebuilt ripple atlas, all coupled thermal arrays and all five corrected comparison arrays were independently re-extracted/recomputed without rerunning SPICE.

| Case | Reference peak °C | Mean-only peak error °C | Corrected peak error °C | Maximum waveform error °C | Limit °C |
|---|---:|---:|---:|---:|---:|
| cold12 | 28.1806 | 1.8745 | 0.0003 | 0.0015 | 1.0000 |
| cold18 | 30.6865 | 3.0340 | 0.0037 | 0.0040 | 1.0000 |
| warm18 | 72.2770 | 3.4464 | 0.0025 | 0.0042 | 2.3638 |
| warm9_holdout | 37.9951 | 1.4642 | 0.1486 | 0.2028 | 1.0000 |
| warm18_ambient40 | 91.0357 | 3.4584 | 0.0024 | 0.0039 | 2.5518 |

![Temperature comparison](r3_temperature_comparison.png)

## Runtime

Warm 18 A detailed online median: 27.467 s, with observed range 15.444–30.427 s. Corrected online median: 0.238082 s. Measured online ratio: 115.37× on this Windows host. Fresh offline construction cost: 102.010 s; first query including setup: 102.248 s; estimated amortization point: 4 matched queries. These are host/workload measurements, not a universal speed guarantee. The fresh R3 offline library and unchanged cold/fixed units were verified and reused during numerical-source qualification.

![Runtime comparison](r3_runtime_comparison.png)

## Numerical source and retained failures

The nominal warm reference separates thermal PWL corners from electrical-clock corners by 20 ps and uses identical decimal text for the two initial-temperature source knots. The exact source-representation error stays within 0.001 °C; no physical model coefficient, initial state, acceptance target or timeout was relaxed. Timestep, tighter-tolerance, stricter convergence and independent passive-thermal checks pass. Sensitivity checks use 10 ps for warm 9 A and 30 ps for warm 18 A, each 10 ps from nominal, and stay within the existing 0.1 °C refinement limit.

The original 10 ps warm18 run, inconsistent-initial-text tighter run, inadmissible 30 ps warm9 source and extra 10 ps warm18 run remain failed and retained. This qualifies the recorded source representation; it does not establish a simulator bug repair or robustness for arbitrary offsets. The initial-rounding diagnostic measured 1.5631940186722204e-13 °C between the first two source values; the earlier aligned protocol's 2.8421709430404007e-14 field instead describes the difference between iteration-0 and iteration-1 initial values. This report corrects that label without changing the frozen protocol or numerical inputs.

## Release boundary

R3 is selected for the versioned review package. The original active model and all protected prior records retain their hashes. Ubuntu native cold reproduction already passes; Ubuntu eSim GUI and full protection, public issue/PR delivery and mentor acceptance remain open. Hardware switching/recovery calibration, avalanche, hotspots and device-to-device variation are outside established claims.
