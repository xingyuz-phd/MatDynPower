# Generate a Simulink model from a MatDynPower case

The MATLAB solver and the Simulink generator accept the same initialized `model` record, event times and output grid. The generated SLX runs in Simulink Normal mode. It uses native Integrator blocks for differential states and calls the device equations in `+devices` at solver evaluations. Run `setupMatDynPower` once per MATLAB session. Simulink is needed to generate and run the SLX. The MATLAB-only solver and the connectivity plot use base MATLAB.

## Import a grid and specify a fault

```matlab
setupMatDynPower();
c = pnnl39.config('baseline');  % use the bundled input files for this example
model = mdp.importCase(c.raw,c.dyr);
model = mdp.addBusFault(model,16,0.1i,0.10,0.20);
times = (0:0.005:0.35).';
r = mdp.simulate(model,times);

mdl = mdp.buildSimulink(model,times,'grid_fault.slx');
open_system(mdl);
out = sim(mdl);
```

Replace `c.raw` and `c.dyr` with paths to compatible files. `mdp.importCase` solves the power flow, initializes each machine and represents each in-service P/Q load by the admittance that draws its RAW power at the solved voltage. The reader targets the supplied RAW v34 layout, AC branches, two-winding transformers and one in-service machine per bus. Each machine needs GENROU, IEEET1 and either HYGOV or TGOV1. The reader covers a subset of PSS/E. Other sections such as fixed shunts and additional DYR control models are outside the importer's coverage.

The fault helper takes an **external bus number**, a finite nonzero per-phase impedance in **ohms**, and application and clearing times in **seconds**. At the fault bus it adds `(baseKV^2/systemMVA)/zOhm` to the diagonal network admittance, then removes the same value at clearing. Use a new output filename when generating a revised study. The model file stores its case snapshot, output times and portable evaluator names. Run `setupMatDynPower` in the matching checkout before reopening it on another machine. Custom device evaluators must be named MATLAB functions on the path, with numeric, logical, text, struct or cell data in the case.

## Inspect the diagram

| Open in the generated model | What it contains |
| --- | --- |
| **Network topology** | A connectivity plot built from the external RAW bus numbers, individual line and transformer circuits, and device terminal connections. Scheduled bus-shunt locations appear in red. The view is also available using `[p,G] = mdp.plotNetwork(model)`; inspect `G.Nodes` and `G.Edges` for identifiers. |
| **Devices** | One named subsystem for each device. Dynamic devices have a continuous Integrator. The local scopes expose the device variables, terminal voltage and current. A machine groups its synchronous machine, exciter and governor states. Its subsystem description lists the RAW unit ID, DYR model names and variable order. |
| **Network DAE** | Solves device algebraic equations and bus current balance from the present differential states. It returns consistent descriptor variables, differential rates and terminal currents. |
| **Scheduled events** | Step blocks mark the switching instants. Simultaneous actions form one stage. Applying or clearing a bus fault leaves device differential states continuous and recomputes the network voltage for the new admittance. |

Edit the source case and rebuild to change the network or the scenario. The topology plot is a view of the case. Supported scheduled actions include bus shunts, generator trips, device-context field changes and forcing breakpoints. Time-triggered or voltage-triggered device state resets, including active UPS ride-through protection, currently require the MATLAB solver. The generator reports an unsupported device or event when it encounters these cases.

## Observe a data center during a grid fault

`buildCase39Fault` replaces the selected Bus 18 load with the project's matched data center and applies a Bus 16 fault from 0.10 to 0.15 s. The short study holds the UPS online in **both** simulations. The regular `makeCase39('matched')` preset retains voltage-triggered protection.

```matlab
[mdl,model,times,study] = buildCase39Fault('site_fault.slx');
r = mdp.simulate(model,times);
out = sim(mdl);

a = mdp.assemble(model);
z = out.yout.getElement(1).Values;
V = complex(z.Data(:,a.vr),z.Data(:,a.vi));
b = find(model.busIDs==18);
plot(r.t,abs(r.V(:,b)), '-', z.Time,abs(V(:,b)), '--')
legend('MATLAB','Simulink')
xlabel('Time (s)')
ylabel('Bus 18 voltage (pu)')
```

To inspect the UPS's AFE energy, use `a.index{study.siteIndex}(1)` for its column in `z.Data` and `r.devices{study.siteIndex}.x(:,1)` for the MATLAB trajectory. The second Simulink output, `out.yout.getElement(2).Values`, packs terminal currents as all real components followed by all imaginary components, in device and then port order. Current is positive into the network. Both solvers enforce the same physical equations. Each chooses its own internal integration steps and can produce small numerical differences.
