# Descriptor component interface

For device $k$, let $w_k$ contain its differential and algebraic variables. A selection matrix $S_k$ takes the connected port voltages from the complex bus vector $V$. Device current is positive **into the network**, in per unit on the system base. The device equations and network balance are

$$
M_k\dot w_k=f_k(t,w_k,S_k V,q_k),\qquad
YV=\sum_k S_k^{\mathsf T} i_k(t,w_k,S_kV,q_k),
$$

where $q_k$ is the device's discrete context. A reactive load that absorbs power contributes negative injected reactive power under this convention. The assembler packs the device variables followed by the real and imaginary bus voltages. Its descriptor matrix is

$$
M=\operatorname{blkdiag}(M_1,\ldots,M_N,0_{2n_b}).
$$

The global residual is `mdp.residual(t,z,zdot,a)` with `a=mdp.assemble(model)`. The local equation rows and complex current-balance rows are evaluated by `mdp.equations`. These functions can also be called directly for equilibrium checks or residual inspection.

## Device record

| Field | Meaning |
| --- | --- |
| `name` | Unique device name |
| `bus` | External bus number for each port, in port order |
| `x0` | Real column vector giving initial differential values and algebraic guesses |
| `M`, `alg` | Real constant local mass matrix and logical mask of algebraic variables and rows. Algebraic rows and columns of `M` are zero; the remaining block is invertible and may be non-diagonal. |
| `context` | Parameters and discrete mode or relay memory |
| `evaluate` | `[f,i] = evaluate(t,x,vPorts,context)` returns one real right-hand-side entry per local variable and one complex injected current per port |
| `variableNames` | Optional labels for local variables |
| `guards`, `transition` | Optional zero-crossing signal and direction, and the local state/context reset on crossing |
| `settle` | Optional discrete update after initialization or an event-induced voltage jump |

For example, a load conductance with time constant `T` can use the local vector `[g; iReal; iImag]` and `M=diag([T,0,0])`. The first row gives `T*dg/dt = gRef-g`. The next two rows equate the load current to `g*V`. The port returns `-complex(iReal,iImag)`. An admittance with an explicit current law can instead use empty local variables and return its current directly. [Executable implementation](../examples/twoBus/makeTwoBus.m)

## Connecting a case

Set `model.busIDs`, `model.Y`, `model.V0` and `model.devices` (a cell array). `model.Y` can be zero if the component list represents the entire network. Provide the network reference and a physically consistent operating point for the study. Initialization holds the differential values fixed and solves for local algebraic quantities and bus voltages. A steady-state start additionally requires zero differential residuals.

Call `mdp.simulate(model,times,options)`. Options include scalar `RelTol`, `AbsTol` and `MaxStep`. A scheduled event supplies `time`, `name` and `apply(t,model,xCells)`, which returns the updated model and local variables. Event changes preserve device and bus ordering, mass blocks and state dimensions. A breaker can disconnect equipment through its context or the network admittance. A parameter jump can change the device context. State-dependent transitions use `guards(t,x,v,c)` to return vectors of values and crossing directions, and `transition(index,t,x,v,c)` to return the updated state and context. A guard must rearm after a transition. Coincident scheduled events retain their declared order; samples at an event report the state after transitions and algebraic reinitialization.

The solver returns `r.t`, `r.busIDs`, `r.V`, per-device trajectories (with the algebraic mask and optional variable names), event times, an initial residual norm, and the maximum algebraic residual of the returned samples. Device currents can be converted to injected complex power by multiplying the port voltage by the conjugate current and the system MVA base. Reverse the sign for load consumption.

## Scope

The equations describe balanced positive-sequence phasors with real device variables. The index-1 algebraic Jacobian must be nonsingular near the operating trajectory. A floating island needs a voltage reference or an explicit disconnection policy. Components with variable rank, state-dependent mass matrices, or higher-index ideal constraints require an equivalent index-1 formulation for this solver.
