# MatDynPower v1.0.0 user guide

## Start a MATLAB session

Open the downloaded repository root in base MATLAB and run `setupMatDynPower();` once per session. It adds the package root and the two runnable example directories. It also returns the repository path if you request an output. From another working folder, first add the repository root with `addpath`. The MATLAB regression suite runs on R2024b. The independent ANDES reference uses Python 3.11. [MATLAB entry points](../Contents.m) · [ANDES environment](../tests/andes/requirements.txt)

## Run a case and inspect its result

```matlab
setupMatDynPower();
model = makeTwoBus();
times = (0:0.005:0.8).';
opts = struct('RelTol',1e-7,'AbsTol',1e-9,'MaxStep',0.01);
r = mdp.simulate(model,times,opts);
plot(r.t,abs(r.V(:,r.busIDs==37)))
xlabel('Time (s)')
ylabel('Bus 37 voltage magnitude (pu)')
disp(r.eventLog)
```

`times` specifies strictly increasing output instants in seconds. The integrator chooses internal steps adaptively. `MaxStep` bounds an internal step. At a scheduled switch, the returned sample includes the applied switch and the recomputed algebraic quantities.

| Result | Meaning |
| --- | --- |
| `r.t`, `r.busIDs`, `r.V` | Each row of `V` is a time sample. Its columns are complex bus-voltage phasors in system pu, ordered by external bus ID in `r.busIDs`. |
| `r.devices{k}.x` | Local differential and algebraic variables in device order. Inspect `.algebraic` and, when supplied, `.variableNames`. |
| `r.devices{k}.current` | Complex currents in system pu, positive into the network. Column `j` corresponds to `r.devices{k}.bus(j)`. At that port, `SbaseMVA*V.*conj(I)` gives injected MW + j MVAr. |
| `r.eventLog` | Two columns containing transition times and event labels. |
| `r.initialResidual` | Infinity norm of the initial descriptor residual using the consistent slope. A steady operating point additionally requires zero differential right-hand sides. |
| `r.maxAlgebraicResidual` | Largest algebraic residual at the returned samples. |

For machine, controller and computing-load state names, see the [device model reference](device-models.md).

## Run an imported study

```matlab
setupMatDynPower();
c = pnnl39.config('matched');
[r,study] = runDescriptor39(c,[0; 0.05; 0.10]);
disp([r.site.P(1),r.site.Q(1)])    % 158 MW and 30 MVAr absorbed
```

This short run checks the initial operating point. Use `[r,study] = runDescriptor39(c);` for the configured event and full study horizon. Use `pnnl39.config('baseline')` for the original network with impedance loads. The example reports generator channels in `r.genBus` order and site demand with a positive consumption sign. `runCase39` is the compatibility entry for the historical fixed-step MATLAB implementation. [Case presets, units and channels](../examples/case39/README.md)

## Build a case or add a device

1. Define `model.busIDs`, `model.Y`, `model.V0` and the cell array `model.devices`. Order the admittance rows and columns and the voltage guess by `busIDs`. Use the external bus numbers in device port records. Give each energized island a voltage reference.
2. Include each branch once, through the admittance matrix or a two-port device. Put study-specific MVA bases, operating points and event schedules in the case builder. [Feeder builder](../examples/twoBus/makeTwoBus.m)
3. Place a new device in one MATLAB function file in `+devices`. Keep the local equations, terminal currents, steady-state initialization and mass matrix in that file. Keep variable names, state ordering and algebraic masks consistent across those functions. [Device contract and worked examples](descriptor-interface.md)
4. Check the local equations at the specified terminal voltage, verify signed terminal power and perturb a state to check its dynamics. Test the device in a small network before adding it to a larger case. [Device operating-point tests](../tests/checkDeviceDefinitions.m)

The solver supports real, constant local mass matrices and index-1 algebraic constraints. The bundled PSS/E importer supports the example's RAW/DYR record types, including two-winding transformers and one generator per generator bus. The network and computing-load models use balanced phasors. [Scope and event semantics](descriptor-interface.md#scope)

## Verify a change

Run `runChecks` during development and `runChecks(true)` for the full MATLAB suite. The full run includes the 30 s data-center case and historical source comparisons. For changes to machine or network dynamics, inspect both the independent ANDES benchmark and the PNNL waveforms. The public PNNL plots cover the original network and generating units. [ANDES verification](../tests/andes/README.md) · [PNNL comparison](validation/pnnl-bus30.md)
