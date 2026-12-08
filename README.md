# MatDynPower

MatDynPower is a MATLAB framework for positive-sequence power-system dynamics. Define a network, attach device models to its buses, and pass the assembled system to a descriptor differential-algebraic equation (DAE) solver. Each device supplies its own equations and terminal currents. The same solver runs a two-bus feeder, a system with multiple dynamic loads, and the PNNL 39-bus example.

## Run a model

From the repository root in MATLAB:

```matlab
addpath(fullfile('examples','twoBus'))
model = makeTwoBus();
r = mdp.simulate(model, (0:0.01:0.8).');
plot(r.t, abs(r.V(:,r.busIDs==37)))
xlabel('Time (s)'); ylabel('Load-bus voltage (pu)')
```

The feeder contains a voltage source, a line, a recovering load, and a switched shunt. A demand step changes the load conductance over time. Closing the shunt changes the terminal voltage immediately, while the conductance state stays continuous. [Two-bus model](examples/twoBus/makeTwoBus.m)

## How the framework works

1. **Describe the system.** A study provides external bus IDs, a network admittance matrix, an initial voltage estimate, a list of devices, and any scheduled events. A line may be represented by a two-port component or included once in the admittance matrix.
2. **Assemble the DAE.** Each device contributes a local mass matrix, differential and algebraic equations, and currents injected into its connected buses. The assembler maps local indices into the global state vector, constructs a sparse mass matrix and adds real and imaginary Kirchhoff current balance equations at every bus.
3. **Integrate and handle events.** The solver finds consistent algebraic initial values and integrates the assembled equations using MATLAB's `ode15s`. Network switching, parameter steps and device relay transitions trigger a new algebraic solution. Requested output times are independent of the adaptive integration steps.
4. **Read the result.** `r.V` holds complex bus phasors, `r.devices{k}.x` the local variables, and `r.devices{k}.current` the complex current at each port. `r.eventLog` records switches and controller transitions.

```matlab
a = mdp.assemble(model);
spy(a.M)                       % differential blocks and algebraic rows
spy(a.JPattern)                % coupling between equations and unknowns
```

## Components and examples

| Location | Contents |
| --- | --- |
| [+mdp](+mdp) | System assembly, residual evaluation, consistent initialization and time integration |
| [+devices](+devices) | Voltage source, passive admittance, line or transformer, recovering load, synchronous generating unit, and UPS-supplied computing load |
| [+psio](+psio) and [+psnet](+psnet) | PSS/E data readers, steady-state network construction and Newton power flow |
| [Two-bus feeder](examples/twoBus) | Minimal worked example with a local differential state, algebraic port currents and a switch |
| [PNNL New England 39-bus study](examples/case39) | Imported network, ten generating units, an optional data center, and two disturbances for cross-validation against ANDES |
| [Tests](tests) | Analytic solutions, multiport connections, non-diagonal mass matrices, relay events and multiple data centers |

Each device type has one MATLAB function file in `+devices`. To change a dynamic model, edit its DAE, steady-state initialization and local mass matrix together in [synchronousMachine.m](+devices/synchronousMachine.m) or [dataCenter.m](+devices/dataCenter.m). Calling either function without arguments returns its model definition. Use `definition.fromOperatingPoint(...)` to initialize an instance from a solved terminal operating point.

The current solver supports real, constant local mass matrices with an invertible differential block and separate index-1 algebraic rows. Dynamic devices exchange balanced complex current and voltage phasors. The synchronous machine, exciter and governor currently form one generating-unit component; the UPS and PSU form one computing-load component. Their internal variables remain accessible. [Device interface and assembly equations](docs/descriptor-interface.md)

## Validation against ANDES

The external benchmark compares MatDynPower's assembled descriptor DAE with an independent ANDES simulation of the same 39-bus RAW/DYR study. It applies a cleared three-phase fault at Bus 16 and, in a separate run, trips the Bus 32 generator. Each run compares all 39 bus voltage magnitudes and the ten machines' rotor frequencies and terminal active/reactive powers.

The [validation protocol](tests/andes/README.md) specifies model mappings, event sampling, tolerances and units. The [ANDES validation workflow](https://github.com/xingyuz-phd/MatDynPower/actions/workflows/andes.yml) publishes both sets of trajectories, overlaid plots and per-channel error metrics. This benchmark covers the network and generating units with impedance loads. The UPS/PSU data-center model has separate model-level and integration regressions.

The December 8, 2026 benchmark passed 69 of 69 channel checks for the generator trip and 68 of 69 for the fault. Bus 30 generator active power exceeded the fault-case tolerances. [Measured errors](tests/andes/README.md#benchmark-results)

### Internal regression checks

```matlab
runChecks          % device equilibria, analytic cases, and short network regressions
runChecks(true)    % also run the full 30 s site case and historical script checks
```
