# Descriptor model and solver interface

[`makeCase39`](../examples/case39/makeCase39.m) supplies the network and device records. [`mdp.assemble`](../+mdp/assemble.m) couples their differential and algebraic equations. [`mdp.simulate`](../+mdp/simulate.m) calls `ode15s` and restores consistency after each switch.

## Equations and units

For device $k$, $w_k$ holds its real local variables and $q_k$ its discrete context. A selection matrix $S_k$ picks the connected terminal voltages from the complex bus vector $V$. The equations are

$$
M_k\dot w_k=f_k(t,w_k,S_kV,q_k),\qquad
YV=\sum_k S_k^{\mathsf T}i_k(t,w_k,S_kV,q_k).
$$

Port currents are positive **into the network** in system pu. At a port with complex voltage `V` and injected current `I`, `study.systemMVA*V.*conj(I)` gives injected complex power in MVA. Reverse the sign to report load demand.

The assembled vector contains all local variables followed by the real and imaginary bus voltages. The mass matrix is block diagonal, with one local block per device and a zero block for the bus equations. [`mdp.residual`](../+mdp/residual.m) evaluates the difference between the mass-weighted slope and the assembled right-hand side.

## Device record

| Field | Purpose |
| --- | --- |
| `name`, `bus` | Unique device identifier and external bus numbers in port order |
| `x0`, `variableNames` | Initial differential values, algebraic guesses and optional labels |
| `M`, `alg` | Constant real mass matrix and logical mask of algebraic variables and equations |
| `context` | Parameters, discrete mode and relay memory |
| `evaluate` | `[f,i] = evaluate(t,x,vPorts,context)` returns a real equation vector and one complex current per port |
| `guards`, `transition`, `settle` | Optional event detection, reset and discrete updates |
| `tick`, `tickStep`, `nextTickEvent` | Sampled control update, clock period and next scheduled mode boundary |

Keep the [device state order](device-models.md) identical across initialization, mass matrix, equation vector and labels. Algebraic rows and columns of `M` are zero. The differential block must be invertible and the algebraic Jacobian nonsingular along the trajectory.

## Inspect a device at the solved operating point

```matlab
c = systemConfig('voltageBand','A');
[model,study] = makeCase39(c);
d = model.devices{study.siteIndex};
v = model.V0(model.busIDs == d.bus);
[f,I] = d.evaluate(0,d.x0,v,d.context);
disp(norm(f,inf))
disp(-study.systemMVA*v*conj(I))  % computing branch demand
```

This check isolates the UPS branch. The separate auxiliary admittance contributes to `r.site.P` and `r.site.Q`. The system initialization holds differential values fixed and solves for bus voltages and local algebraic variables. Check both the local equilibrium and the network residual after changing device parameters.

## Switching and records

A scheduled event provides `time`, `name` and an `apply(t,model,xCells)` callback. For the bus 3 studies, clearing removes the shunt and opens line 3–4 at the same instant. Changes preserve the device and bus order, state dimensions and mass blocks.

The UPS advances relay memory only on accepted controller ticks. When a switch occurs, the solver discards later trial values, applies the state reset and solves the algebraic equations again. A sample at a switching instant reports the resulting state. The controller trace retains the measurements that caused the switch.

The requested output grid, adaptive integration steps and relay sampling clock serve different purposes. `MaxStep` bounds internal integration steps. The relay always uses its own 0.5 ms clock in the three supplied studies. See [reading a trajectory](vrt-benchmark.md#reading-a-trajectory) for the returned channels.
