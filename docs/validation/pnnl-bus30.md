# PNNL waveform comparison and the Bus 30 HYGOV decision

**MatDynPower v1.0.0 retains the original HYGOV water-column equation on the machine base.** The PNNL Bus 32 trip provides the clearest evidence. In the first ten seconds after the trip, the original model follows the rise and oscillations of the 480 MVA hydro unit's terminal active power more closely than the ANDES-aligned implementation.

![Bus 30 active power after a Bus 16 fault (upper panels) and a Bus 32 generator trip (lower panels), with early and extended time windows. The solid blue original model tracks the visible PSS/E points more closely after the trip.](figures/pnnl-bus30.png)

The solid blue line is the released MatDynPower formulation. The dashed orange line is a diagnostic MatDynPower variant that matches the ANDES governor equations and the mechanical-torque convention across the generating fleet. Open circles mark columns in the PNNL image where the PSS/E trace is visible. The right panels extend the time window. [Full-size figure](figures/pnnl-bus30.png) · [Digitized points and time-matched candidate values](data/pnnl-bus30.csv)

## Study and reference

The two implementations used the original 39-bus network and generating units. The study RAW and DYR are byte-identical to PNNL's PSS/E inputs. Bus 30 starts at 250 MW and uses GENROU, IEEET1 and HYGOV. The power flow uses scheduled P/Q loads, converted to their equivalent impedances at the operating point for the time-domain runs.

| Disturbance | PNNL timing |
| --- | --- |
| Three-phase fault at Bus 16 | Apply the shunt through `j0.1` ohm at 5.0 s and clear it at 5.1 s |
| Generator trip at Bus 32 | Disconnect unit 1 at 5.0 s |

PNNL published overlaid PSS/E, PSLF and PSCAD figures. Its repository supplies a script that exports PSS/E channels but does not include the original channel CSV. The reference here is terminal P30 in MW, digitized from the upper-left PSS/E panel. Comparisons use the published time axis without fitting a time shift. These runs cover the system with its original loads. [PNNL PSS/E script](https://github.com/pnnltestsystem/Enhanced-IEEE-39-Bus-System-with-Inverter-based-Resources-on-Multi-Time-Scale-Platforms/blob/f187cc4980bff013f2582a2c1caaa4ab1bec6abc/Enhanced%20IEEE%2039-Bus%20System/PSSE/Disturbance.py) · [Fault figure](https://github.com/pnnltestsystem/Enhanced-IEEE-39-Bus-System-with-Inverter-based-Resources-on-Multi-Time-Scale-Platforms/blob/f187cc4980bff013f2582a2c1caaa4ab1bec6abc/Enhanced%20IEEE%2039-Bus%20System/BusFault/ActivePower_Busfault.png) · [Trip figure](https://github.com/pnnltestsystem/Enhanced-IEEE-39-Bus-System-with-Inverter-based-Resources-on-Multi-Time-Scale-Platforms/blob/f187cc4980bff013f2582a2c1caaa4ab1bec6abc/Enhanced%20IEEE%2039-Bus%20System/GenTrip/ActivePower_gentrip.png)

## Measured agreement

RMSE below is in MW, evaluated at the centers of the visible PSS/E ink in the indicated image columns. Early and extended trip windows share samples. The water-only diagnostic changes the water-flow equation in the original model. The ANDES-aligned diagnostic also changes other governor terms and the torque interface.

| Event and evaluation window | Visible columns | MatDynPower v1 | ANDES-aligned | Water-only change |
| --- | ---: | ---: | ---: | ---: |
| Bus 16 fault, 5.25–10 s | 45 | 20.23 | 24.65 | 19.22 |
| Bus 32 trip, 5.25–15 s | 64 | **3.67** | 11.41 | 14.03 |
| Bus 32 trip, 5.25–29.8 s | 124 | **3.06** | 11.24 | 10.40 |

The fault panel resolves about 11.6 MW per vertical pixel and 0.056 s per horizontal pixel. Moving the calibration by up to one pixel on each axis can reverse the ranking. The trip panel resolves about 2.06 MW and 0.084 s per pixel. Applying the same calibration shifts to both curves leaves the original formulation ahead by **5.30–8.29 MW RMSE** over 5.25–15 s. Overlapping traces hide parts of the PSS/E curve. The scores describe the visible samples and retain the uncertainty of reading a raster plot.

## Equation retained for v1

With machine-base flow $q$, gate opening $g$, and water head $h=(q/g)^2$ in the operating range, the released model uses

$$
T_w\dot q=1-h,\qquad T_w=0.965\ \mathrm{s}.
$$

The network base is 100 MVA. Expressing ANDES 1.10.0's water-flow implementation on the same machine base yields an effective coefficient of `(480/100) × 0.965 = 4.632 s`. Both reach the same initial flow, gate and head. Gate motion then produces different transient water flow and mechanical power. The trip waveform and the single-equation intervention support retaining the DYR time constant on the machine base for this benchmark. The comparison does not independently identify every governor or swing-equation term. [Released device](../../+devices/synchronousMachine.m) · [HYGOV term-by-term experiment](https://github.com/xingyuz-phd/MatDynPower/actions/runs/48027027580)

The separate v1.0.0 ANDES comparison used a 1.0 s event and a 3 s horizon. The recorded run flagged the P30 fault channel under the published acceptance limits. [Archived ANDES protocol and results](https://github.com/xingyuz-phd/MatDynPower/blob/bbd5a087100219469d32382a9abd16cfbd2af5ec/tests/andes/README.md)

## Reproduce the comparison

To recompute the trip row from the permanent CSV, run the following in MATLAB from the repository root. Columns ending in `_mw` hold active power in MW. The low and high ink values describe the visible vertical pixel span in each image column.

```matlab
a = readtable(fullfile('docs','validation','data','pnnl-bus30.csv'),'TextType','string');
selected = a.event=="trip" & a.time_s>=5.25 & a.time_s<=15;
reference = a.psse_visible_mw(selected);
candidates = [a.matdynpower_v1_mw(selected), a.andes_aligned_mw(selected), a.water_only_mw(selected)];
sqrt(mean((candidates-reference).^2,1))    % 3.6732, 11.4141, 14.0308 MW
```

To rerun the candidate simulations, check out the pinned diagnostic revision below in a separate checkout. From that checkout run `addpath('tests/andes'); runHydroAudit('results/variants')` in MATLAB R2024b. Use Python 3.11 to install `tests/andes/requirements.txt`, run `python tests/andes/run_reference.py --output results/andes`, then `python tests/andes/compare_pnnl.py`. The script verifies the original PNNL image hashes, extracts the visible pixels and generates the figure and score table. [Pinned diagnostic source](https://github.com/xingyuz-phd/MatDynPower/tree/ca6395e39b87ebfbed50f90f7b55ebf653ce57cc) · [Recorded run](https://github.com/xingyuz-phd/MatDynPower/actions/runs/48028479287/job/147347086846)
