# MatDynPower

MatDynPower v1.0.0 is a MATLAB framework for balanced, positive-sequence power-system dynamics. A case connects devices to buses. Each device provides its descriptor equations, mass matrix, operating-point initializer and terminal currents. The solver assembles the system, integrates it with `ode15s` and restores algebraic consistency after switches.

## Run a first model

Open the repository root in MATLAB and run the two-bus feeder. The demand changes at 0.15 s and a shunt closes at 0.40 s. The project uses base MATLAB and is tested with R2024b.

```matlab
setupMatDynPower();
r = runTwoBus(false);
plot(r.t, abs(r.V(:,r.busIDs==37)))
xlabel('Time (s)')
ylabel('Bus 37 voltage magnitude (pu)')
```

To run your own case, pass its model record and output times to `mdp.simulate`. The examples use this same interface. [User guide](docs/user-guide.md) · [Device model reference](docs/device-models.md) · [Device and solver interface](docs/descriptor-interface.md) · [MATLAB function index](Contents.m)

## Project layout

| Location | Purpose |
| --- | --- |
| [+mdp](+mdp) | Assemble device equations and network current balance, find consistent initial conditions, integrate and process events |
| [+devices](+devices) | One file per device type. Includes synchronous generating units, UPS-supplied computing loads, passive components and a recovering load |
| [+psio](+psio) and [+psnet](+psnet) | Import supported PSS/E data, construct network admittances and solve the operating point |
| [Two-bus feeder](examples/twoBus/makeTwoBus.m) | Small example of multiport connections, load dynamics and switching |
| [New England 39-bus example](examples/case39/README.md) | PNNL network and ten generators, with an optional data center at Bus 18 |
| [Tests](tests) | Analytic, device, integration and cross-simulator checks |

## Validation and the HYGOV decision

**Version 1 retains the original machine-base HYGOV water-flow equation.** At Bus 30, the DYR value is `Tw = 0.965 s`. Following a Bus 32 generator trip, the original model matched PNNL's published PSS/E active-power trace with **3.67 MW RMSE** over 5.25–15 s. The ANDES-aligned equations gave **11.41 MW**. Changing only the water-flow term increased the error to **14.03 MW**. These errors use identifiable PSS/E pixels in the published plot. [PNNL waveform comparison, data and model decision](docs/validation/pnnl-bus30.md)

The independent ANDES 1.10.0 benchmark compares 39 bus voltages and ten machines' rotor frequencies and terminal P/Q. The original model passes all 69 channel checks for the trip and 68 of 69 for the fault. The strict comparator flags the Bus 30 active-power difference. The UPS/PSU model has separate device and integration regressions. [ANDES protocol and results](tests/andes/README.md)

```matlab
runChecks          % quick framework, device and example checks
runChecks(true)    % also run the 30 s site case and historical source comparisons
```
