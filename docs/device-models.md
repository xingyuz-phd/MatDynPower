# Device model reference

Device records contain local variables and currents injected into their connected buses. The state order in this reference is the order of `r.devices{k}.x`. The corresponding bus and port ordering are stored in `r.devices{k}.bus`. All times are in seconds. [Descriptor interface](descriptor-interface.md)

## Synchronous generating unit

One generating-unit device combines GENROU, IEEET1 and one governor. For a new instance, use `def = devices.synchronousMachine();` followed by `d = def.fromOperatingPoint(name,bus,V0,S0,unit,base);`. Supply terminal voltage `V0` and injected complex power `S0` in system pu. The `unit` record carries `mbase` in MVA, the GENROU and IEEET1 coefficient vectors, and one HYGOV or TGOV1 vector. The `base` record carries `sbase` in MVA and `f0` in Hz. [Generating-unit implementation](../+devices/synchronousMachine.m)

| Columns | Local names | Meaning |
| --- | --- | --- |
| 1–2 | `delta`, `dw` | Electrical rotor angle in radians and rotor-speed deviation in pu. Rotor frequency is `base.f0*(1+dw)`. |
| 3–6 | `Eqp`, `Edp`, `psikd`, `psikq` | Transient internal voltages and damper-winding flux variables in rotor coordinates |
| 7–10 | `Vm`, `VR`, `Efd`, `xF` | Terminal-voltage measurement, regulator output, field voltage and exciter feedback state. The measurement row becomes algebraic for `TR <= 1e-6`. |
| 11–14, HYGOV | `xGov1` through `xGov4` | Filtered governor error, gate-command integrator, actual gate opening and water flow |
| 11–14, TGOV1 | `xGov1` through `xGov4` | Valve/governor lag and turbine lag. Slots 13–14 are reserved algebraic zeros. |
| 15–16 | `id`, `iq` | Algebraic stator currents on the machine MVA base. The device scales its terminal injection to the system base. |

Initialization derives the rotor angle, winding states and control references from `V0` and `S0`, then checks the local equations and port power. When changing a governor, check both equilibrium and a disturbed operating point. For HYGOV, the latter distinguishes the machine-base DYR water time constant from a system-base rescaling. [Bus 30 validation](validation/pnnl-bus30.md)

## UPS-supplied computing load

Use `def = devices.dataCenter();` and `p = def.parameters(f0);` to obtain the model parameters. Create an online equilibrium with `def.fromOperatingPoint(name,bus,V0,p,siteMVA,systemMVA,work)`. Optional final inputs configure the voltage relay and a mode schedule. `work` specifies the chip workload profile. The case builder supplies the computing-equipment and network MVA bases. [Data-center implementation](../+devices/dataCenter.m) · [Initialization example](descriptor-interface.md#maintaining-a-device)

| Columns | Local names | Meaning |
| --- | --- | --- |
| 1–4 | `Eafe`, `Evsi`, `Epfc`, `Ebuck` | Capacitor energies at the UPS DC link, VSI output, PSU PFC DC link and buck output. The corresponding voltage magnitudes follow from `sqrt(2*E./p.C)` in the positive-energy range. |
| 5–9 | `xiAFE`, `xiBat`, `xiVSI`, `xiPFC`, `xiBuck` | PI integrals for the active front end, battery converter, voltage-source inverter, power-factor correction stage and buck converter |
| 10–11 | `iAFE`, `gBypass` | Algebraic active-current command aligned with terminal voltage and bypass conductance, on the computing-equipment base |

The four energy rows have mass coefficients `1/(2*pi*f0)`. The five PI rows have unit coefficients and the two port rows have zero coefficients. The port converts site-base current to system pu and returns negative injection for consumption. Discrete context stores the operating mode and relay timers. Modes are online, battery backup, bypass and recovery. The 39-bus example represents the site's auxiliary consumption with a separate admittance. [Site composition and workload presets](../examples/case39/README.md#bus-18-model)

## Network and load components

| Constructor in `devices` | Local variables and behavior |
| --- | --- |
| [voltageSource](../+devices/voltageSource.m)`(name,bus,E,Z)` | A source behind finite nonzero impedance injects `(E-V)/Z`. |
| [admittance](../+devices/admittance.m)`(name,buses,Y)` | A passive one-port or multiport element injects `-Y*vPorts` in port order. |
| [branch](../+devices/branch.m)`(name,fromBus,toBus,zSeries,bTotal,tap)` | A two-port pi branch with total charging susceptance and a complex tap on the from side. Defaults are zero charging and unit tap. |
| [recoveringLoad](../+devices/recoveringLoad.m)`(name,bus,V0,demand,tau)` | One conductance state `g` follows `tau*dg/dt = demand-g`. Algebraic `iReal`, `iImag` represent the absorbed current `g*V`; the port returns its negative. |
