# Cross-validation against ANDES

This benchmark runs MatDynPower and ANDES separately from the 39-bus study inputs. The MATLAB solver exports the assembled descriptor solution. The Python runner builds and solves the power flow and time-domain simulation in ANDES and reads its native result channels. Neither solver uses a trajectory produced by the other.

## Study

| Setting | Specification |
| --- | --- |
| Power flow and dynamics | Supplied 100 MVA, 60 Hz RAW/DYR study; 10 GENROU machines with IEEET1 excitation, one HYGOV and nine TGOV1 governors |
| Loads | Constant P/Q for power flow; 100% equivalent impedance at the solved operating point for dynamics |
| Fault case | Bus 16 three-phase shunt fault through `j0.1` ohm, applied at 1.0 s and cleared at 1.1 s |
| Trip case | Bus 32 generator disconnected at 1.0 s |
| Observation | 0–3 s; MatDynPower grid of 5 ms. Record 39 bus voltage magnitudes, 10 electrical rotor frequencies and 10 pairs of terminal P/Q injections. |

The reference runner pins ANDES and prepares input records for its PSS/E reader. Inspect the [runner](run_reference.py) for the exact field mapping, settings and generator disconnection. The original RAW/DYR stay in [the example directory](../../examples/case39/data). Native machine/governor implementations can differ; in particular the two implementations may convert governor output to accelerating torque differently when speed departs from synchronous speed. Machine terminal P/Q use the network-injection sign, and F is rotor speed expressed in Hz.

## Comparison rules

The comparator checks steady-state agreement at the first sample and calculates channel-wise maximum and RMS error after the disturbance. A reference waveform is interpolated only inside each continuous interval. At the exact switching timestamps, an ANDES stored value and a MATLAB stored value may represent different sides of the switch. These exact samples remain visible in the CSVs and figures and are omitted from the error statistics. The first common sample after each switch is included. After a generator trip, its terminal P and Q must vanish in each simulation. Its disconnected rotor frequency is scored only over the connected interval. Each simulation must also show the voltage collapse and recovery at the faulted bus.

| Channel | Initial tolerance | Post-disturbance peak tolerance | Post-disturbance RMS tolerance |
| --- | ---: | ---: | ---: |
| Bus voltage magnitude | 0.000002 pu | 0.02 pu | 0.005 pu |
| Rotor frequency | 0.00001 Hz | 0.1 Hz | 0.03 Hz |
| Terminal active power | 0.01 MW | 5% of machine MVA rating | 2% of machine MVA rating |
| Terminal reactive power | 0.01 MVAr | 5% of machine MVA rating | 2% of machine MVA rating |

Each channel must pass its own limits. `metrics.csv` includes the number of samples, initial error, peak error, RMS error, effective physical-unit tolerances and time of maximum error. The plots show selected traces; all channels enter the tabulated comparison.

## Benchmark results

MATLAB R2024b and ANDES 1.10.0 produced the following results on December 8, 2026. The maxima below are taken over individual channels in each group. Each machine's P/Q acceptance limits use its own MVA rating. [Run summary](https://github.com/xingyuz-phd/MatDynPower/actions/runs/48023447149) · [Both trajectories, overlay plots and channel metrics](https://github.com/xingyuz-phd/MatDynPower/actions/runs/48023447149/artifacts/16151026523)

| Event | Channels within limits | Maximum voltage error (pu) | Maximum rotor frequency error (Hz) | Maximum P error (MW) | Maximum Q error (MVAr) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Bus 16 fault | 68 / 69 | 0.010119 | 0.063342 | 120.239 | 57.757 |
| Bus 32 trip | 69 / 69 | 0.000704 | 0.018737 | 19.177 | 1.440 |

All initial channels passed. The only failed transient was the active injection of the 480 MVA hydro unit at Bus 30 during the fault scenario. Its peak absolute difference was **54.489 MW at 1.885 s**, 0.785 s after clearing. Its RMS difference was **22.956 MW**. The limits for this machine were 24 MW peak and 9.6 MW RMS. The comparison workflow reports a failure when either limit is exceeded.

The two HYGOV implementations use different gate-controller equations. MatDynPower integrates the filtered governor error with gain `1/(r*Tr)` and limits gate-opening speed at the servo. The pinned ANDES model integrates its filtered error directly and applies its rate limiter to the gate-command integrator. [MatDynPower generating unit](../../+devices/synchronousMachine.m) · [ANDES HYGOV source](https://github.com/CURENT/andes/blob/3c793ea8dc21a1fd30f339f9e5f2e8819c0d3b65/andes/models/governor/hygov.py)

In a separate sensitivity run, both solvers used the Bus 31 TGOV1 model and parameters at Bus 30. The other nine generators, network, events and acceptance limits were identical to the reference run. All 138 checks passed. The fault-case P30 result is sensitive to the governor choice. This experiment does not isolate the contribution of each HYGOV term. The published benchmark uses the original HYGOV record. [Sensitivity run with the alternative governor](https://github.com/xingyuz-phd/MatDynPower/actions/runs/48023858853)

## Relation to the v1 HYGOV decision

Version 1 retains the machine-base DYR water-flow coefficient. For the PNNL Bus 32 trip the original model is closer to the published PSS/E Bus 30 active-power waveform. The comparator continues to report the single out-of-tolerance P30 fault channel. The PNNL comparison uses the published 5 s disturbance time. [Waveform overlays, uncertainty and measured errors](../../docs/validation/pnnl-bus30.md)

## Reproduce

From the repository root, run the MATLAB exporter and Python reference separately:

```matlab
addpath('tests/andes')
exportMatDynPower('results/matdynpower')
```

```sh
python -m pip install -r tests/andes/requirements.txt
python tests/andes/run_reference.py --output results/andes
python tests/andes/compare.py results
```

The [GitHub workflow](https://github.com/xingyuz-phd/MatDynPower/actions/workflows/andes.yml) publishes an `andes-validation` artifact with both solver exports, numerical results and waveform overlays. MATLAB regression tests for the data-center branch, converter states and supervisory modes are maintained separately. A site-level cross-simulator comparison would require an independent implementation of the computing-load equations in ANDES.
