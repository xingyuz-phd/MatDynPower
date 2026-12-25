# Device model reference

The [case builder](../examples/case39/makeCase39.m) connects devices by external bus number. Each device provides local equations, terminal currents, initial values and a mass matrix. The columns below refer to `r.devices{k}.x` from `runDescriptor39`. The field `variableNames` identifies them by name.

## Synchronous machines

[`devices.synchronousMachine`](../+devices/synchronousMachine.m) combines a GENROU machine, an IEEET1 exciter and a HYGOV or TGOV1 governor. The initializer solves the winding and controller equilibria from terminal voltage and injected power.

| Columns | Variables | Interpretation |
| --- | --- | --- |
| 1–2 | `delta`, `dw` | Electrical rotor angle in radians and speed deviation in pu. Frequency is `60*(1+dw)` Hz. |
| 3–6 | `Eqp`, `Edp`, `psikd`, `psikq` | Transient voltages and damper flux variables |
| 7–10 | `Vm`, `VR`, `Efd`, `xF` | Terminal voltage measurement, regulator, field voltage and exciter feedback |
| 11–14 | `xGov1` through `xGov4` | HYGOV filter, gate command, gate and flow. TGOV1 uses two lags and two algebraic zeros. |
| 15–16 | `id`, `iq` | Algebraic stator currents on the machine base |

The terminal voltage measurement is algebraic for `TR <= 1e-6`. Use the returned `algebraic` mask when selecting differential states.

## Grid-following and grid-forming converters

[`devices.gfl`](../+devices/gfl.m) and [`devices.gfm`](../+devices/gfm.m) use a 1,000 MVA device base. Both initialize the grid-side current, filter voltage, converter-side current and controller integrals at the solved dispatch. Their angles are measured from the common synchronous axis. Their speed variable is absolute pu, so frequency is `60*omega` Hz.

| Variables | GFL columns | GFM columns |
| --- | --- | --- |
| Angle and speed, `theta`, `omega` | 1–2 | 1–2 |
| Filter capacitor voltage, `vfd`, `vfq` | 3–4 | 3–4 |
| Outer-loop states | 5–8, `pm`, `qm`, `sigmaP`, `sigmaQ` | 5–7, `voc`, `xiD`, `xiQ` |
| Current PI integrals, `gammaD`, `gammaQ` | 9–10 | 8–9 |
| Converter current, `icd`, `icq` | 11–12 | 10–11 |
| Grid current, `igd`, `igq` | 13–14 | 12–13 |

[`mixedConfig39`](../examples/case39/mixedConfig39.m) fixes the following settings across all three studies.

- **GFL, bus 35.** PLL bandwidth 8 Hz. Both power controllers use proportional gain 0.4 and integral gain 5.
- **GFM, bus 38.** Damping coefficient 40, reactive droop 0.10 and voltage-loop bandwidth 80 Hz.
- **Both converters.** Current-loop bandwidth 500 Hz. A circular limiter scales the current command to a maximum magnitude of 1.2 pu. Back-calculation feeds the difference between limited and raw commands to the outer integrators.

`r.iRef` and `r.iLim` record the raw and limited command magnitudes. The physical current `r.iCv` follows the filter dynamics and can exceed the command limit transiently. `r.aw` records the norm of the anti-windup correction. These arrays use generator column order and contain `NaN` for synchronous machines.

## UPS and computing load

[`devices.dataCenter`](../+devices/dataCenter.m) uses a dedicated computing-equipment MVA base. The [site model](../examples/case39/README.md#bus-18-model) adds the auxiliary admittance separately.

| Columns | Variables | Interpretation |
| --- | --- | --- |
| 1–4 | `Eafe`, `Evsi`, `Epfc`, `Ebuck` | Capacitor energies at the UPS DC link, inverter output, power-factor correction stage and buck output |
| 5–9 | `xiAFE`, `xiBat`, `xiVSI`, `xiPFC`, `xiBuck` | Converter PI integrals |
| 10–11 | `iAFE`, `gBypass` | Algebraic active current and bypass conductance |

The UPS stores its operating mode, voltage history and timers in the device context. The [relay guide](vrt-benchmark.md#what-the-controller-measures) explains the transfer conditions. `r.site.itMW` is power drawn at the UPS input. `r.site.chipMW` is power delivered to the computing load. Battery discharge can sustain the latter while the grid input is zero.
