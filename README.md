# MatDynPower

MatDynPower simulates how a data center's voltage ride-through (VRT) controller affects synchronism in a 39-bus power system. The model combines eight synchronous machines, a grid-following converter at bus 35, a grid-forming converter at bus 38 and a UPS-backed data center at bus 18. Each comparison keeps the operating point, fault and converter tuning fixed.

## Run a comparison

Open the repository root in MATLAB or GNU Octave. The network and device data are included. A full comparison can take several minutes.

```matlab
q = runBenchmark('voltageBand');
plotBenchmark(q);
disp(q(1).summary)
disp(q(2).summary)
```

The expected outcome is **loss of synchronism in run 1 and a stable response in run 2**. Both controllers wait 200 ms before starting recovery. Run 2 also requires the measured voltage to remain between 0.95 and 1.05 pu throughout that interval.

## Choose a study

Pass one of these names to [`runBenchmark`](runBenchmark.m). Each run starts from the same 60 Hz, 100 MVA system.

| Study | Disturbance at 10 s | What changes from run 1 to run 2 |
| --- | --- | --- |
| `voltageBand` | Bus 3, j7 Ω, 266.60 ms, line 3–4 opens at clearing | Add the voltage band at fixed 200 ms dwell |
| `reconnectionDelay` | Same bus 3 fault and line outage | Extend the dwell from 200 ms to 2 s without an extra voltage band |
| `envelope` | Bus 2, j0.1 Ω, 231 ms, all lines retained | Change the low-voltage envelope and return rule together, from AA to BB |

The bus 3 studies share their first run. Preserve the exact clearing time when reproducing the comparison. The stability boundary is close to this operating point.

## Work with the model

- [Benchmark guide](docs/vrt-benchmark.md) explains the relay, reference outcomes and stability criteria.
- [User guide](docs/user-guide.md) shows how to inspect records, edit a controller and run tests.
- [39-bus system](examples/case39/README.md) documents the dataset, dispatch and site composition.
- [Device models](docs/device-models.md) lists controller settings, local states and units.
- [Descriptor interface](docs/descriptor-interface.md) explains the equations, device records and switching logic.
