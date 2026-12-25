# Data center VRT benchmark

Run commands from the repository root. Each pair uses the same solved operating point, device tuning, dynamic states and disturbance. The default pair isolates the return voltage band.

```matlab
q = runBenchmark();                    % voltageBand, A then B
plotBenchmark(q);
disp(q(1).summary); disp(q(2).summary);
d = runBenchmark('reconnectionDelay'); % 0.2 s versus 2 s
e = runBenchmark('envelope');          % AA versus BB
```

## Cases

| Study | Three-phase shunt at 10 s | Run 1 | Run 2 |
| --- | --- | --- | --- |
| voltageBand | Bus 3, j7 ohm, 273.26 ms | No extra gate | 0.95 to 1.05 pu |
| reconnectionDelay | Same as voltageBand | 200 ms | 2000 ms |
| envelope | Bus 2, j0.1 ohm, 231 ms | Envelope A, return A | Envelope B, return B |

The bus 3 studies both use envelope A. The first pair holds dwell at 200 ms. The second pair has no extra voltage gate. Clearing removes the shunt with the network intact. The first run of both pairs is identical. The bus 2 study changes two factors. Use the crossed cases below for attribution. Its return A is a 5 s wait with no extra gate, and return B requires 2 s in the band. The two letters in `c.policy` identify the template. The effective settings are always in `c.site.relay`.

```matlab
ab = systemConfig('envelope','AB');
ba = systemConfig('envelope','BA');
crossed = runBenchmark({ab,ba});
```

## Model and relay

- The 60 Hz, 100 MVA positive-sequence network uses the included PNNL RAW and DYR files. Retain eight synchronous machines. Replace the generators at 35 and 38 by a GFL and a GFM, respectively. Each device in `+devices` implements its local equations and terminal currents. Shared tuning is in `mixedConfig39`.
- The matched site replaces load 1 at bus 18. At the solved voltage the computing branch draws 128 MW and the fixed admittance draws 30 MW and 30 Mvar. Workload is constant at 0.8. The rest of the static loads are admittances.
- Leaving 0.90 to 1.10 pu starts the abnormal-voltage clock. The request relay is enabled at 5 s. A continuous envelope violation for 50 ms transfers the UPS to battery backup. Inspect `+pnnl39/vrtPolicy.m` and `+pnnl39/config.m` for the piecewise-linear knots and lookup time caps.
- Once the request clears, the return timer accumulates uninterrupted qualifying time. A renewed request or loss of eligibility resets the timer. After qualification the battery current moves toward zero at 0.5 pu/s. Recovery start and online completion are distinct events.

## Designing a new return policy

```matlab
c = systemConfig('voltageBand','B');
c.site.relay.reconnect = 0.20;            % seconds
c.site.relay.reconnectBand = [.96 1.04]; % local voltage, pu
trial = runBenchmark(c);
% Alternative stateless margin, replacing only the additional band
c.site.relay.returnGate = @(t,v,x) min(v-.96,1.04-v);
trial2 = runBenchmark(c);
```

The optional callback receives time in seconds, local voltage magnitude in pu and the nine computing states in device order. Return a finite continuous scalar, nonnegative for eligible. Clear the callback to restore the configured band. The relay still enforces the envelope, request, dwell and recovery ramp. Keep the function free of side effects. A solver can evaluate rejected or repeated steps. Implement a dynamic controller with explicit states and events in the device model.

## Read the output

| Field of `q(k).r` | Meaning |
| --- | --- |
| `t`, `V`, `busIDs` | Seconds, complex bus phasors in pu and their bus numbers |
| `angle`, `f`, `genBus`, `kind` | Continuous electrical state angles in rad, reported frequency channels in Hz and generator metadata |
| `iRef`, `iLim`, `iCv`, `aw` | IBR command, limited command, converter current and anti-windup magnitudes on device base |
| `site.P`, `site.Q`, `site.itMW` | Total grid draw in MW and Mvar, UPS input in MW |
| `site.iBat`, `site.mode`, `site.returnTimer`, `site.vrtLog` | Battery current in pu (negative on discharge), mode, active backup dwell in s, event log |

Modes 0, 1, 2 and 3 denote online, backup, bypass and recovery. Use `mixedReference39(r)` to obtain prefault-referenced angles in degrees relative to the synchronous center of inertia. Use continuous state angles directly. A second phase unwrap can hide a slip.

## Reference results and checks

Octave 11.3.0 with ode15s, relative tolerance 3e-6, absolute tolerance 3e-8 and maximum step 20 ms. Report times can vary across solvers. The default pair loses synchronism in A after online completion (about 12.095 s), with the first qualifying sample near 12.535 s. B starts recovery near 12.776 s and remains stable through 32 s. The longer ungated delay also gives a stable run. In the bus 2 pair AA slips before recovery and BB settles. This tuned operating point is sensitive to clearing time.

`assessMixed39` requires a full turn of relative rotor displacement with at least 0.2 Hz signed slip for 200 ms. It also screens for persistent voltage collapse and inverter drift. A stable verdict requires at least 10 s after clearing and the last online event, plus the final 3 s checks in `mixedCriteria39`. Treat numerical failures and inconclusive records separately. The runner can end confirmed loss records at an early checkpoint. Never extrapolate a stopped trace.

```matlab
setupMatDynPower(); addpath('tests');
testIBRDevices(); testVrtPolicy(); testMixed39();
testMixedAssessment39(); testBenchmark();
tight = runBenchmark('voltageBand',struct('RelTol',3e-7,'AbsTol',3e-9,'MaxStep',.005));
```

The full runs can take several minutes. Set the option `Progress` to true for event messages. Generated trajectories stay local.
