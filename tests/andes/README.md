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
