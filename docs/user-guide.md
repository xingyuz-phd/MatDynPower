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
plotBenchmark(q);
for k = 1:numel(q)
    disp(q(k).summary.status)
    disp(q(k).summary.events)     % time in seconds, new UPS mode
    disp(q(k).summary.lossPair)   % external bus numbers for a rotor slip
end
r = q(2).r;
v18 = abs(r.V(:,r.busIDs == 18));
h = mixedReference39(r);
angle32_34 = h.deg(:,r.genBus == 32) - h.deg(:,r.genBus == 34);
```

The site can return to backup during recovery. Inspect all events before interpreting the first recovery and last online times. Keep each run's own time vector because confirmed loss can end a run early. The [channel reference](vrt-benchmark.md#reading-a-trajectory) describes the relay clock and units.

## Edit the return rule

Create two copies of the same case. Change one parameter and leave the fault and numerical settings identical.

```matlab
a = systemConfig('voltageBand','A');
b = a;
b.site.relay.reconnectBand = [.95 1.05];
q = runBenchmark({a,b},struct('Progress',true));
```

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
```

After running the supplied voltage-band pair, use `testBandResults(q)` to check the verdicts, transfer timing, voltage qualification and shared trajectory before the first return. See [benchmark guide](vrt-benchmark.md#reproducibility) for a tighter integration check.
