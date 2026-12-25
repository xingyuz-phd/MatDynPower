# MatDynPower

MatDynPower simulates how a data center's voltage ride-through (VRT) controller affects synchronism in a 39-bus power system. The model combines eight synchronous machines, a grid-following converter at bus 35, a grid-forming converter at bus 38 and a UPS-backed data center at bus 18. Each comparison keeps the operating point, fault and converter tuning fixed.

## Generate the study figures

Open the repository root in MATLAB or GNU Octave. Octave PDF export requires gnuplot with the `pdfcairo` terminal. The network and device data are included. A full pair can take several minutes.

```matlab
plotBenchmark()                       % results/voltageBand
plotBenchmark('reconnectionDelay')    % results/reconnectionDelay
plotBenchmark('envelope')             % results/envelope
```

Each command simulates one pair and writes the PDFs without opening a figure window. The default `plotBenchmark()` is equivalent to `plotBenchmark('voltageBand')`. The [figure guide](docs/user-guide.md#export-the-report-figures) lists the six PDFs for each study and four additional views for `voltageBand`.

## Choose a study

Run A is solid black and run B is dashed gray. Their verdicts come from the recorded trajectories. All three studies use the same 60 Hz system on a 100 MVA base.

| Study | Disturbance at 10 s | A | B |
| --- | --- | --- | --- |
| `voltageBand` | Bus 3, j7 Ω, 266.60 ms, line 3–4 opens at clearing | 200 ms, no extra band | 200 ms within 0.95–1.05 pu |
| `reconnectionDelay` | Same bus 3 fault and outage | 200 ms, no extra band | 2 s, no extra band |
| `envelope` | Bus 2, j0.1 Ω, 231 ms, all lines retained | AA, envelope A, 500 ms, no extra band | BB, envelope B, 2 s within 0.95–1.05 pu |

The times in columns A and B are **return dwell times**. Both `voltageBand` runs require 200 ms inside the VRT envelope. B also requires the measured voltage at bus 18 to stay inside the narrower band for those same 200 ms. The separate delay for transferring to battery is 200 ms in every run.

## Inspect and reuse a simulation

```matlab
q = runBenchmark('voltageBand');
fig = plotBenchmark(q);                % interactive overview only
disp(q(1).summary)
disp(q(2).summary)
plotBenchmark(q,fullfile('results','voltageBand'))  % export without rerunning
```

The overview accepts a single record or any array of custom runs. The report layout uses a complete preset pair. Keep the exact clearing times when reproducing the comparison. The stability boundary is close to this operating point.

## Work with the model

- [Benchmark guide](docs/vrt-benchmark.md) explains the relay, reference outcomes and stability criteria.
- [User guide](docs/user-guide.md) shows how to inspect records, export figures, edit a controller and run tests.
- [39-bus system](examples/case39/README.md) documents the dataset, dispatch and site composition.
- [Device models](docs/device-models.md) lists controller settings, local states and units.
- [Descriptor interface](docs/descriptor-interface.md) explains the equations, device records and switching logic.
