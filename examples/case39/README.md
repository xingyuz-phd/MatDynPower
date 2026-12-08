# PNNL New England 39-bus example

This example uses the PNNL New England 39-bus system and optionally replaces the original Bus 18 load with a grid-coupled RMS model of data-center computing equipment. Bus 16 is the fault location. The supplied 39-bus MATLAB program, RAW network and DYR dynamics are included for comparison.

## Run the descriptor model

From the repository root in MATLAB, run the matched site for a short output grid.

```matlab
setupMatDynPower();
c = pnnl39.config('matched');
[r, study] = runDescriptor39(c,(0:0.01:0.1).');
plot(r.t, abs(r.V(:,r.busIDs==18)))
```

Use `runDescriptor39` for the configured study horizon and output grid. The case builder supplies its external bus numbers and operating point to the same assembler and solver as the two-bus example. The following sections describe the dataset and the original fixed-step reference study.

## Historical fixed-step reference

Open the repository root in MATLAB. The solver uses base MATLAB.

```matlab
runChecks                         % numerical regression checks
r = runCase39('matched');          % 158 MW + j30 MVAr initially at Bus 18
plotCase39(r)
c = case39Config('emt');           % EMT workload and event timing
r = runCase39(c);
plotCase39(r)
```

| Preset | What changes |
| --- | --- |
| `baseline` | Reproduces the supplied static-load network and original generator-trip setup. Bus 32 trips at 5 s. Modified Euler uses 0.004166 s and records every fourth step. Set `c.event='fault'` for the source's alternative Bus 16 fault. |
| `matched` | Replaces Bus 18 load ID 1 at the original solved operating point. The initial workload is 0.8 pu. The UPS branch draws 128 MW and the auxiliary equivalent draws 30 MW and 30 MVAr. The 0.5 Hz workload modulation starts at 20 s. |
| `emt` | Uses the EMT site annotation of 200 MW at 1 pu workload as a sizing target at the original solved Bus 18 voltage. Initial demand is recalculated because the local workload starts at 0.1 pu, then ramps to 0.8 pu from 2 to 2.5 s. |
| `nameplate` | Uses the same timing with an explicit 90 MVA computing-equipment base, corresponding to 60 parallel 1.5 MVA UPS units in the EMT case. The resulting MW follow the equations. |

The three dynamic-site presets default to a Bus 16 fault from 10.0 to 10.1 s and run for 30 s. Fault impedance is the supplied phasor script's `j0.1` ohm on the Bus 16 voltage base. After 20 s the local workload alternates between 0.24 and 1.04 pu, with a time average of 0.8 pu. Set `c.work.waveAt=Inf` to disable modulation. The historical fixed-step solver uses a 0.5 ms step in the site presets. For the descriptor solver, `c.dt*c.stride` sets the default output spacing and `ode15s` chooses internal integration steps. Use `runChecks(true)` to run the full 30 s case and compare all bus and generator output channels against the supplied MATLAB script through both its generator trip and its cleared fault.

## Change a study

```matlab
setupMatDynPower();
c = pnnl39.config('matched');
c.event = 'none';
c.site.modeSchedule = [1 2; 2 0];  % enter bypass at 1 s; return online at 2 s
c.work.waveAt = Inf;
c.stop = 3;
[r,study] = runDescriptor39(c);
r.initialResidual                 % initial descriptor consistency
study.siteMVA                     % computing-equipment MVA base
r.eventLog                        % actual applied events and transfers
plot(r.t, r.site.P)               % positive MW = site consumption
```

## Project map

| Location | Responsibilities |
| --- | --- |
| [case configuration](+pnnl39/config.m) | Dataset paths, events, solver settings, site sizing, VRT and workload |
| [data](data) | Supplied PSS/E v34 RAW network and DYR device parameters |
| [+psio](../../+psio) | RAW/DYR parsing, supported device records and external bus numbers |
| [+psnet](../../+psnet) and [+case39legacy](+case39legacy) | Y-bus, Newton power flow, load conversion, generator Norton equivalent, fault stamps and coupled network solution |
| [Synchronous generating unit](../../+devices/synchronousMachine.m) | GENROU machine, IEEET1 exciter, HYGOV/TGOV1 governors, initialization and state limits |
| [Data center](../../+devices/dataCenter.m) | Paper parameters, nine-state dynamics, equilibrium, workload and UPS supervisory logic |
| [Reference integrator](+case39legacy/simulateReference.m) | Event handling, coupled predictor/corrector, and output channels |
| [Numerical checks](+case39legacy/numericalChecks.m) | Numerical acceptance tests for the supplied dataset, paper model and network coupling |
| [reference](reference) | Original single-file MATLAB program supplied with this project |

The dataset has 39 buses, 10 machines, 34 lines, 12 transformers, and 19 in-service loads. Although the DYR filename contains `only_TGOV1`, Bus 30 uses HYGOV and buses 31–39 use TGOV1. The input reader follows this dataset's PSS/E v34 conventions, including one machine per generator bus and two-winding transformers. Extend the parsers and initialization together when adding additional PSS/E record types.

## Bus 18 model

The original load is identified by bus number **and** load ID. Its MW and MVAr participate in power-flow initialization at the replacement operating point. During dynamics the original load stamp is removed exactly once. Other loads retain the source program's constant-impedance conversion.

The paper model represents the balanced computing branch. Its four energy states belong to the UPS DC link, inverter output capacitor, PFC DC link and buck output. Five controller integrals belong to the AFE, battery converter, VSI, PFC and buck. The model uses the paper's buck capacitance of 2.5 pu and its local-to-common-base conversion. The descriptor solver couples the UPS port current and positive-sequence terminal voltage through network current balance. The historical solver evaluates the same coupling at both Modified Euler stages. The per-phase power balance and the three-phase terminal power follow the source equations.

The paper specifies active power at the port. The separate auxiliary equivalent is 30 MW and 30 MVAr at the original solved Bus 18 voltage. Its admittance is fixed and its absorbed P and Q vary with voltage squared. This follows the voltage dependence of the EMT static branch and provides an editable site approximation. Motor/VFD dynamics, transformer voltage drop, negative sequence and harmonic ripple are outside this implementation. The 200 MW annotation and the 90 MVA UPS nameplate are separate study choices. A 200 MW target refers to the complete modeled site at the sizing voltage, including converter losses and auxiliary demand.

The online, backup, bypass and recovery modes are available. The automatic relay compares the solved voltage with the moving EMT ride-through envelope after the 5 s enable. It applies the 0.05 s trip delay and 5 s return delay to the resulting request. Scheduled transfers can exercise bypass. The paper's standalone prescribed sag and preselected transfer timestamps are replaced by closed-loop operation on the network. AFE current follows the positive-sequence voltage angle; the balanced phasor model does not simulate PLL angle dynamics.

## External validation

The original static-load network is also simulated independently in ANDES. The benchmark covers the Bus 16 fault and Bus 32 generator trip. The channel definitions, event conventions and acceptance criteria are listed in the [ANDES protocol](../../tests/andes/README.md). The published PSS/E Bus 30 trip waveform supports the original HYGOV water-column equation. [PNNL comparison](../../docs/validation/pnnl-bus30.md)

## Outputs and checks

| Output | Meaning |
| --- | --- |
| `r.V`, `r.busIDs` | Complex system-base bus-voltage phasors and corresponding external bus numbers |
| `r.Eterm`, `r.f`, `r.Pgen`, `r.Qgen` | Online terminal voltage magnitude (pu), rotor frequency (Hz), active power (MW) and reactive power (MVAr), ordered by `r.genBus` |
| `r.site.P`, `r.site.Q` | Total site MW and MVAr absorbed at Bus 18 |
| `r.site.itMW`, `r.site.chipMW`, `r.site.work` | UPS grid-input MW, delivered chip MW and local workload command (pu) |
| `r.site.states`, `r.site.volts` | Four energies followed by five PI integrals; voltages ordered AFE, VSI, PFC, buck (pu) |
| `r.site.mode` | 0 online, 1 battery backup, 2 bypass, 3 soft recovery |
| `r.initialResidual`, `r.maxAlgebraicResidual` | Descriptor solver consistency at initialization and maximum algebraic residual at reported samples |
| `study.siteMVA` | Computing-equipment MVA base returned by `runDescriptor39` |
| `r.initial`, `r.maxPortResidual` | Historical `runCase39` outputs for initial operating-point checks and site-voltage reconstruction |

The regression suite includes the original Bus 18 voltage (1.0308265553 pu), frozen-state fault insertion, generator trip, static-load replacement, an independent step response of the paper model, automatic battery transfer, and scheduled bypass. In the stiff-source test the local workload changes from 0.8 to 1 pu at the solved Bus 18 voltage. At 20 ms, using a 0.5 ms step, the expected UPS input is 136.0144453 MW. These checks verify the implementation and make subsequent refactors comparable. A point-by-point EMT validation would also require matched site composition, sensor filtering and PSCAD output channels.

## Model sources

- [PNNL enhanced IEEE 39-bus test system](https://github.com/pnnltestsystem/Enhanced-IEEE-39-Bus-System-with-Inverter-based-Resources-on-Multi-Time-Scale-Platforms)
- [Data-center RMS model and paper benchmarks, pinned implementation](https://github.com/xingyuz-phd/Data-Center-Analytical-Dynamic-Model/tree/4fd66189ea509b49667f3f82807ea767edfe7d59/RMS)
- [DC-EMT v1 and the Bus 18 site](https://github.com/xingyuz-phd/Generic-EMT-Modeling-of-Data-Center-Load)
