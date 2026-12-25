# Running and inspecting a study

Start from the repository root. [`systemConfig`](../systemConfig.m) creates one variant and sets up the MATLAB path. [`runBenchmark`](../runBenchmark.m) accepts a study name, a configuration or a cell array of configurations.

## Inspect the operating point

This short check uses the configured bus 3 study before the fault. It gives access to individual device records without running a full comparison.

```matlab
c = systemConfig('voltageBand','B');
[r,study] = runDescriptor39(c,[0; 0.05; 0.10]);
disp([r.site.P(1), r.site.Q(1)])   % 158 MW, 30 MVAr
disp([r.initialResidual, r.maxAlgebraicResidual])
k = study.genIndices(r.genBus == 35);
disp(r.devices{k}.variableNames)
```

`runDescriptor39` retains local device variables, injected currents and mode context. For a complete comparison, `runBenchmark` returns the physical channels in `q(k).r` and the assessment in `q(k).summary`. It omits the per-device records to reduce memory use.

## Read the event sequence

```matlab
q = runBenchmark('voltageBand');
fig = plotBenchmark(q);
for k = 1:numel(q)
    disp(q(k).summary.status)
    disp(q(k).summary.events)     % time in seconds, new UPS mode
    disp(q(k).summary.lossPair)   % external bus numbers for a rotor slip
end
```

[`plotBenchmark(q)`](../plotBenchmark.m) opens one interactive overview for a single result, a pair or an array of custom results. It writes no files. Zooming the shared time axis keeps the five panels aligned. Each curve ends at its own final sample. The return timer uses the 0.5 ms controller trace, so a completed dwell remains visible even when power samples are farther apart.

The first two panels show the change in relative angle from the last prefault sample and the difference in electrical rotor speeds in Hz. For bus 3 studies the pair is SM 32 minus SM 34. For the bus 2 study it is SM 32 minus SM 39. The plotted comparison stays fixed even if another pair triggers the loss criterion first.

The site can transfer to backup again during recovery. Inspect all events before interpreting first recovery and final online times. See the [channel reference](vrt-benchmark.md#reading-a-trajectory) for units and mode codes.

## Export the report figures

MATLAB writes vector PDFs. In GNU Octave, install gnuplot with `pdfcairo` support. Use Times New Roman for the intended typography. Export commands run without visible plots unless you assign a figure output.

| Command | Action |
| --- | --- |
| `plotBenchmark()` or `plotBenchmark('voltageBand')` | Simulate the band comparison and write to `results/voltageBand/` |
| `plotBenchmark('reconnectionDelay')` | Simulate the dwell comparison and write to `results/reconnectionDelay/` |
| `plotBenchmark('envelope')` | Simulate AA and BB and write to `results/envelope/` |
| `plotBenchmark(q,folder)` | Export the recorded preset pair to a chosen folder, reusing the simulation |
| `fig = plotBenchmark(q,folder)` | Export and open the interactive overview |

The named-study folders are relative to the repository root. To export a saved pair, keep the original run order and the complete `r` and `summary` records. [`renderBenchmark39`](../renderBenchmark39.m) creates the destination folder. All three pairs share six figures.

| File | Content |
| --- | --- |
| `sm_angles.pdf` | Change in rotor separation from the prefault value |
| `sm_frequencies.pdf` | Electrical rotor speed difference in Hz |
| `dc_response.pdf` | Total site demand, UPS grid input, battery current and UPS mode |
| `bus_voltages.pdf` | Voltage magnitudes at the fault bus, bus 18 and bus 32 |
| `vrt_timer.pdf` | Metered voltage, active limits and qualifying return time in ms |
| `sm_individual.pdf` | Center-of-inertia-relative angle changes and electrical rotor speeds for all eight machines |

The `voltageBand` pair adds four views. `return_window.pdf` compares the first return attempts. `site_power.pdf` and `site_voltage.pdf` show the bus 18 response. `recovery.pdf` follows B through its battery and recovery intervals.

## Edit the return rule

Create two copies of the same case. Change one setting and leave the fault and numerical options identical.

```matlab
a = systemConfig('voltageBand','A');
b = a;
b.site.relay.reconnectBand = [.95 1.05];
q = runBenchmark({a,b},struct('Progress',true));
```

The solid black curve is A and the dashed gray curve is B. Both wait 200 ms after return becomes eligible. A requires only the VRT envelope. B requires the envelope and the additional voltage band continuously over the same 200 ms. This return timer is independent of the 200 ms trip timer.

`reconnect` sets uninterrupted eligibility time in seconds. `reconnectBand = []` removes the additional voltage requirement. An optional `returnGate` function overrides that band. It receives time, measured voltage and nine computing states, and returns a finite scalar. Nonnegative values permit the dwell timer to advance while the envelope also permits return. Keep the callback free of side effects.

## Check the installation

```matlab
setupMatDynPower();
addpath('tests');
testBenchmark();
testIBRDevices();
testSyncedVrt();
testMixed39();
testMixedAssessment39();
testPlotBenchmark();    % short, hidden overview checks
```

After running the supplied voltage-band pair, use `testBandResults(q)` to check the verdicts, transfer timing, voltage qualification and shared trajectory before the first return. See [benchmark guide](vrt-benchmark.md#reproducibility) for a tighter integration check.
