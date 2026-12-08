# MatDynPower

MatDynPower v1.0.0 is a MATLAB framework for balanced, positive-sequence power-system dynamics. A case connects devices to buses. Each device provides its descriptor equations, mass matrix, operating-point initializer and terminal currents. The solver assembles the system, integrates it with `ode15s` and restores algebraic consistency after switches.

## Run a first model

Open the repository root in MATLAB and run the two-bus feeder. The demand changes at 0.15 s and a shunt closes at 0.40 s. The example uses base MATLAB R2024b.

```matlab
setupMatDynPower();
r = runTwoBus(false);
plot(r.t, abs(r.V(:,r.busIDs==37)))
xlabel('Time (s)')
ylabel('Bus 37 voltage magnitude (pu)')
```

To run your own case, pass its model record and output times to `mdp.simulate`. The examples use this same interface. [User guide](docs/user-guide.md) · [Device model reference](docs/device-models.md) · [Device and solver interface](docs/descriptor-interface.md) · [MATLAB function index](Contents.m)

## Run the same case in Simulink

With Simulink installed, build an executable model from the same case record and output times used by `mdp.simulate`. The import and fault helpers accept external RAW bus numbers.

```matlab
setupMatDynPower();
c = pnnl39.config('baseline');              % paths to the bundled RAW and DYR
model = mdp.importCase(c.raw,c.dyr);
model = mdp.addBusFault(model,16,0.1i,0.10,0.20);  % bus, ohms, on/off in s
times = (0:0.005:0.35).';
mdl = mdp.buildSimulink(model,times,'grid_fault.slx');
out = sim(mdl);                             % or open_system(mdl) and click Run
```

The prototype supports scheduled disturbances and continuous device dynamics. The guide includes a Bus 18 data-center example with its UPS held online, the mapping of diagram blocks to devices, and how to read the same voltage from both runs. [Simulink guide](docs/simulink.md)

## Project layout

| Location | Purpose |
| --- | --- |
| [+mdp](+mdp) | Assemble device equations and network current balance, find consistent initial conditions, integrate and process events |
| [+devices](+devices) | One file per device type. Includes synchronous generating units, UPS-supplied computing loads, passive components and a recovering load |
| [+psio](+psio) and [+psnet](+psnet) | Import supported PSS/E data, construct network admittances and solve the operating point |
| [Two-bus feeder](examples/twoBus/makeTwoBus.m) | Small example of multiport connections, load dynamics and switching |
| [New England 39-bus example](examples/case39/README.md) | PNNL network and ten generators, with an optional data center at Bus 18 |
