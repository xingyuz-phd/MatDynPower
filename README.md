# MatDynPower

MatDynPower v1.0.0 is a MATLAB framework for balanced, positive-sequence power-system dynamics. A case connects devices to buses. Each device provides its descriptor equations, mass matrix, operating-point initializer and terminal currents. The solver assembles the system, integrates it with `ode15s` and restores algebraic consistency after switches.

## Reproduce the 39-bus voltage ride-through study

From the repository root, compare two data center return policies with a fixed 200 ms delay. The second policy also requires 0.95 to 1.05 pu at bus 18. Both runs use eight synchronous machines, a GFL at bus 35 and a GFM at bus 38. The bus 3 shunt lasts 266.60 ms. Clearing opens line 3-4 in both runs.

```matlab
q = runBenchmark('voltageBand');
plotBenchmark(q);
disp({q.summary})
```

The [VRT benchmark guide](docs/vrt-benchmark.md) covers all three cases, the synchronized EMT-RMS relay, reference outcomes, tests and controller customization. Use `runBenchmark('voltageBand',struct(),'legacy')` for the earlier continuous relay or `'originalFault'` for its original disturbance with the sampled controller. The full benchmark was exercised with GNU Octave 11.3.0.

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

## Project layout

| Location | Purpose |
| --- | --- |
| [+mdp](+mdp) | Assemble device equations and network current balance, find consistent initial conditions, integrate and process events |
| [+devices](+devices) | One file per device type. Includes synchronous generating units, UPS-supplied computing loads, passive components and a recovering load |
| [+psio](+psio) and [+psnet](+psnet) | Import supported PSS/E data, construct network admittances and solve the operating point |
| [Two-bus feeder](examples/twoBus/makeTwoBus.m) | Small example of multiport connections, load dynamics and switching |
| [New England 39-bus example](examples/case39/README.md) | PNNL network and ten generators, with an optional data center at Bus 18 |
