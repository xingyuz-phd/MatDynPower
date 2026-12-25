# Data center VRT benchmark

Run commands from the repository root. Each pair uses the same solved operating point, device tuning, dynamic states and disturbance. The default pair isolates the return voltage band.

```matlab
q = runBenchmark();                    % voltageBand, A then B
plotBenchmark(q);
disp(q(1).summary); disp(q(2).summary);
d = runBenchmark('reconnectionDelay'); % 0.2 s versus 2 s
e = runBenchmark('envelope');          % AA versus BB
```

## Cases and profiles

| Study | Three-phase shunt at 10 s | Run 1 | Run 2 |
| --- | --- | --- | --- |
| voltageBand | Bus 3, j7 ohm, 266.60 ms | No extra gate | 0.95 to 1.05 pu |
| reconnectionDelay | Same as voltageBand | 200 ms | 2000 ms |
| envelope | Bus 2, j0.1 ohm, 231 ms | Envelope A, return A | Envelope B, return B |

The default profile is `synced`. The bus 3 event represents a line-end fault. Clearing removes the fault shunt and opens line 3-4 in the same event, including its two charging admittances. There is no reclosure. The bus 2 event removes only the shunt. The 200 ms ungated case is shared by the two bus 3 studies. The first pair holds dwell at 200 ms. The second pair has no extra gate. Both use envelope A.

The two letters in `c.policy` identify the starting template. Read the effective settings from `c.site.relay`. In the bus 2 study, return A uses the reference 500 ms dwell with no extra gate. Return B requires 2 s in the band. Envelope B is an experimental lower curve with (s, pu) pairs (0, 0.35), (0.15, 0.35), (0.5, 0.50), (1.5, 0.70) and (2, 0.90). Its upper curve is unchanged. The AA versus BB comparison changes two factors. Use AB and BA for crossed controls.

| Profile | Controller | Bus 3 contingency |
| --- | --- | --- |
| synced | Sampled EMT-RMS detector | 266.60 ms, line 3-4 opens |
| originalFault | Same sampled detector | Original 273.26 ms shunt, grid intact |
| legacy | Original linear lookup and timings | Original 273.26 ms shunt, grid intact |

```matlab
q = runBenchmark('voltageBand',struct(),'originalFault');
old = runBenchmark('voltageBand',struct(),'legacy');
oldCase = systemConfig('envelope','AA','legacy');
ab = systemConfig('envelope','AB');
ba = systemConfig('envelope','BA');
crossed = runBenchmark({ab,ba});
```

Only the legacy profile uses the 5 s enable, 50 ms trip and linear envelopes with the previous time caps. Its bus 2 return A waits 5 s. The original `runCase39` fixed-step examples retain the historical relay. Use the descriptor solver for the new mixed cases.

## Model and relay

- The 60 Hz, 100 MVA positive-sequence model uses the PNNL RAW and DYR files. Eight machines keep their original dynamics. A GFL at bus 35 and a GFM at bus 38 preserve the solved dispatch. Tuning is fixed in `mixedConfig39`.
- The matched site replaces load 1 at bus 18. The computing branch draws 128 MW at the operating point and a fixed admittance draws 30 MW and 30 Mvar. The workload is 0.8. The other loads are admittances.
- The reference is [dc_vrt.m at 2187a06](https://github.com/xingyuz-phd/Data-Center-Analytical-Dynamic-Model/blob/2187a06690e249c3783ce97b5204e456bf79ea7e/RMS/dc_vrt.m) with [normal-case meter settings](https://github.com/xingyuz-phd/Data-Center-Analytical-Dynamic-Model/blob/2187a06690e249c3783ce97b5204e456bf79ea7e/RMS/DC_RMS_Normal.m#L58-L68). The controller clock is 0.5 ms. Its meter linearly resamples the local magnitude at 64 samples per cycle, takes the trailing one-cycle RMS, and holds the latest reading. Only the relay uses the meter. Power equations use the solved phasor.
- A reading in 0.90 to 1.10 pu resets the excursion clock and restores those normal limits. For an abnormal reading, use elapsed time since the last normal sample. Lookup selects the next knot, including an exact knot, and holds the last value beyond 2 s. The formulas below are for envelope A.
- The request relay is enabled at 1 s. A continuous 200 ms outside the moving limits starts backup. The default controller waits 500 ms back inside the limits to reconnect. The bus 3 studies override this dwell explicitly. Any renewed request or loss of return eligibility clears the return timer. The battery current ramps toward zero at 0.5 pu/s. Another violation can interrupt recovery. A completed ramp is logged as online.

| Excursion age in seconds | Low (pu) | High (pu) |
| --- | ---: | ---: |
| Initial abnormal sample at zero age | 0.50 | 1.30 |
| (0, 0.5] | 0.50 | 1.20 |
| (0.5, 1.0] | 0.70 | 1.20 |
| (1.0, 1.5] | 0.70 | 1.10 |
| Over 1.5 | 0.90 | 1.10 |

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

The optional callback receives time in seconds, metered voltage magnitude in pu and the nine computing states in device order. Return a finite continuous scalar, nonnegative for eligible. Clear the callback to restore the configured band. The relay still enforces the envelope, request, dwell and recovery ramp. Keep the function free of side effects. A solver can evaluate rejected or repeated steps. Implement a dynamic controller with explicit states and events in the device model.

## Read the output

| Field of `q(k).r` | Meaning |
| --- | --- |
| `t`, `V`, `busIDs` | Seconds, complex bus phasors in pu and their bus numbers |
| `angle`, `f`, `genBus`, `kind` | Continuous electrical state angles in rad, reported frequency channels in Hz and generator metadata |
| `iRef`, `iLim`, `iCv`, `aw` | IBR command, limited command, converter current and anti-windup magnitudes on device base |
| `site.P`, `site.Q`, `site.itMW` | Total grid draw in MW and Mvar, UPS input in MW |
| `site.iBat`, `site.mode`, `site.returnTimer`, `site.vrtLog` | Battery current in pu (negative on discharge), mode, active backup dwell in s, event log |

For sampled cases, `r.site.vrtTrace` records each 0.5 ms clock tick. The eight columns are time (s), raw voltage, measured voltage, excursion age (s), lower limit, upper limit, request flag and qualifying dwell (s). The last column captures elapsed time just before switching. Both the measurement and the requested action come from the pre-contact state at a tick. A scheduled topology change at the same time is applied before measurement. Phasor outputs at the switching instant include the resulting mode change. The solver discards speculative states beyond the first accepted contact action and restarts from a consistent network solution.

Modes 0, 1, 2 and 3 denote online, backup, bypass and recovery. Use `mixedReference39(r)` to obtain prefault-referenced angles in degrees relative to the synchronous center of inertia. Use continuous state angles directly. A second phase unwrap can hide a slip.

## Reference results and checks

Use the supplied 266.60 ms value without rounding it to a control tick. Solver defaults are relative tolerance 3e-6, absolute tolerance 3e-8 and maximum step 20 ms. In GNU Octave 11.3.0 the ungated policy starts recovery at 10.470 s, completes it near 12.092 s and loses synchronism near 12.33 s. The band-qualified policy starts recovery near 11.83 s, transfers to battery a second time, then restores the site near 16.2 s. It settles through 32 s. The 2 s ungated policy also settles. In the bus 2 study AA slips and BB settles. The original bus 3 shunt with the updated relay gives two stable runs. The transition region is narrow and the precise events depend on integration accuracy.

`assessMixed39` requires a full turn of relative rotor displacement with at least 0.2 Hz signed slip for 200 ms. It also screens for persistent voltage collapse and inverter drift. A stable verdict requires at least 10 s after clearing and the last online event, plus the final 3 s checks in `mixedCriteria39`. Treat numerical failures and inconclusive records separately. The runner can end confirmed loss records at an early checkpoint. Never extrapolate a stopped trace.

```matlab
setupMatDynPower(); addpath('tests');
testIBRDevices(); testVrtPolicy(); testSyncedVrt(); testMixed39();
testMixedAssessment39(); testBenchmark();
tight = runBenchmark('voltageBand',struct('RelTol',3e-7,'AbsTol',3e-9,'MaxStep',.005));
```

For an optional direct comparison, add the reference RMS folder to the MATLAB path and call `testSyncedVrt(@dc_vrt)`. The local tests work without that external file. To assert both full-order band verdicts and the order of events, call `testBandResults(q)` on the default pair.

The full runs can take several minutes. Set the option `Progress` to true for event messages. Generated trajectories stay local.
