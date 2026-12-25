# Data center voltage ride-through benchmark

The three comparisons use one [39-bus system](../examples/case39/README.md), fixed workload and common converter tuning. Each fault starts at 10 s. The scheduled end is 32 s. A run can end early after confirmed instability or a numerical failure.

```matlab
band = runBenchmark('voltageBand');
delay = runBenchmark('reconnectionDelay');
env = runBenchmark('envelope');
plotBenchmark(band);
```

## What each comparison tests

| Study | Run 1 | Run 2 |
| --- | --- | --- |
| `voltageBand` | 200 ms dwell inside envelope A | Same dwell with an extra 0.95–1.05 pu requirement |
| `reconnectionDelay` | 200 ms dwell inside envelope A | 2 s dwell inside envelope A |
| `envelope` | AA uses envelope A and 500 ms dwell | BB uses envelope B and 2 s dwell within 0.95–1.05 pu |

Both bus 3 studies apply a balanced j7 Ω shunt for **266.60 ms**. At 10.26660 s the shunt clears and line 3–4 opens permanently, including both charging admittances. The first run is identical in these two studies. Use `voltageBand` to isolate the voltage requirement and `reconnectionDelay` to isolate the dwell time.

The `envelope` study applies a balanced j0.1 Ω shunt at bus 2 for **231 ms**. Clearing leaves the network intact. AA and BB change two settings together. The first letter selects the envelope, the second selects the return rule. Read the effective settings from `q(k).r.config.site.relay` for any study.

## What the controller measures

The UPS relay uses the [sampled VRT algorithm](https://github.com/xingyuz-phd/Data-Center-Analytical-Dynamic-Model/blob/2187a06690e249c3783ce97b5204e456bf79ea7e/RMS/dc_vrt.m) and [one-cycle meter settings](https://github.com/xingyuz-phd/Data-Center-Analytical-Dynamic-Model/blob/2187a06690e249c3783ce97b5204e456bf79ea7e/RMS/DC_RMS_Normal.m#L58-L68). Every 0.5 ms it samples the magnitude of the bus 18 phasor. The meter interpolates these values onto a 3,840 Hz clock, computes RMS over the latest 64 samples and holds the most recent reading for the controller. The electrical model uses the solved phasor directly.

A reading in 0.90–1.10 pu resets the excursion clock. Otherwise the relay measures elapsed time since the last normal reading and uses the first table knot at or after that elapsed time. It holds the last limits beyond 2 s.

| Excursion age (s) | A low (pu) | B low (pu) | Common high (pu) |
| --- | ---: | ---: | ---: |
| 0 | 0.50 | 0.35 | 1.30 |
| (0, 0.15] | 0.50 | 0.35 | 1.20 |
| (0.15, 0.50] | 0.50 | 0.50 | 1.20 |
| (0.50, 1.00] | 0.70 | 0.70 | 1.20 |
| (1.00, 1.50] | 0.70 | 0.70 | 1.10 |
| Above 1.50 | 0.90 | 0.90 | 1.10 |

The relay is enabled at 1 s. A continuous 200 ms outside the applicable limits transfers the UPS to battery. While on battery, the return timer starts at the first eligible sample. A new violation or a departure from the required return band resets the timer. Once the dwell is complete, battery current ramps toward zero at 0.5 pu/s. A new trip can interrupt this recovery. The UPS logs `online` when the ramp finishes.

## Expected response

The table gives approximate times in seconds from the start of the simulation, using GNU Octave 11.3.0 and the benchmark solver defaults. A dash means the event did not occur within the recorded trajectory.

| Configuration | First backup | First recovery | Last online | Outcome |
| --- | ---: | ---: | ---: | --- |
| Bus 3, 200 ms without band | 10.2165 | 10.470 | 12.092 | Rotor slip near 12.33 s |
| Bus 3, 200 ms with band | 10.2165 | 11.829 | 16.193 | Stable after a second battery transfer |
| Bus 3, 2 s without band | 10.2165 | 15.836 | 17.458 | Stable |
| Bus 2, AA | 10.2160 | — | — | Rotor slip near 12.20 s while on battery |
| Bus 2, BB | 10.8985 | 16.294 | 17.915 | Stable |

The bus 3 example distinguishes a slip **after full return** from the bus 2 loss while still on battery. Use the event log to follow repeated transfers. The first recovery time alone cannot show whether the controller completed the ramp.

## Reading a trajectory

Each `q(k).r` uses its own output times. The [user guide](user-guide.md) shows how to inspect these arrays.

| Fields | Meaning |
| --- | --- |
| `t`, `V`, `busIDs` | Time in seconds, complex bus voltages in pu and their column identifiers |
| `angle`, `f`, `genBus`, `kind` | Continuous state angles in radians, frequency in Hz and source identifiers |
| `Pgen`, `Qgen`, `Eterm` | Power injected into the network in MW and MVAr, and terminal voltage magnitude in pu |
| `iRef`, `iLim`, `iCv`, `aw` | Converter command, limited command, converter-side current and anti-windup correction magnitudes on device base |
| `site.P`, `site.Q`, `site.itMW` | Total load in MW and MVAr, and computing branch input in MW |
| `site.mode`, `site.iBat`, `site.returnTimer` | UPS mode, battery current in pu (negative on discharge) and qualifying dwell in seconds |
| `site.vrtLog`, `site.vrtTrace` | Relay events and measurements on the independent controller clock |

UPS modes are 0 online, 1 backup, 2 bypass and 3 recovery. The eight columns of `vrtTrace` give time, raw voltage magnitude, metered voltage, excursion age, low limit, high limit, request flag and qualifying dwell. Scheduled network changes precede a coincident reading. The relay measures before switching the contactor, while a trajectory sample at the same time shows the resulting state.

## Reproducibility

Use the exact clearing times. Rounding to the controller grid can change the result. The solver defaults are `RelTol = 3e-6`, `AbsTol = 3e-8` and `MaxStep = 0.02` s. To check sensitivity to integration accuracy, run the same pair with tighter settings.

```matlab
opts = struct('RelTol',3e-7,'AbsTol',3e-9,'MaxStep',.005);
q = runBenchmark('voltageBand',opts);
addpath('tests');
testBandResults(q);
```

[`assessMixed39`](../examples/case39/assessMixed39.m) checks for a change of at least 360° in relative rotor angle and at least 0.2 Hz of slip in the same direction, sustained for 200 ms. `tLoss` marks the first qualifying sample and `tConfirmed` the end of the required dwell. Closely spaced slips can change the first reported pair as tolerances change. The assessment also checks inverter drift and persistent undervoltage.

Stability requires at least 10 s of observation after both clearing and final return, plus checks on voltage, frequency, oscillations and site demand over the last 3 s. Inspect `summary.reason` for `inconclusive` or `numerical` outcomes. The [criteria](../examples/case39/mixedCriteria39.m) are fixed across the three studies.
