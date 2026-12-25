# 39-bus system

[Run a comparison](../../README.md) · [Relay and stability checks](../../docs/vrt-benchmark.md) · [Device models](../../docs/device-models.md)

The three studies share a balanced positive-sequence network at 60 Hz on a 100 MVA base. The [input files](data) come from the [PNNL enhanced IEEE 39-bus system](https://github.com/pnnltestsystem/Enhanced-IEEE-39-Bus-System-with-Inverter-based-Resources-on-Multi-Time-Scale-Platforms). The importer reads the PSS/E RAW network and DYR dynamics. The network contains 39 buses, 34 lines and 12 two-winding transformers.

## Operating point

[`makeCase39`](makeCase39.m) builds one device per generating unit. The GFL at bus 35 and GFM at bus 38 take their terminal voltages and complex power injections from the solved power flow. Their initialization accounts for the filter and grid-side reactor. This preserves dispatch across all comparisons.

| Bus | Device |
| --- | --- |
| 30 | GENROU synchronous machine with IEEET1 excitation and HYGOV governor |
| 31–34, 36–37, 39 | GENROU synchronous machines with IEEET1 excitation and TGOV1 governors |
| 35 | Grid-following converter with PLL and active and reactive power control |
| 38 | Grid-forming converter with frequency and voltage droop |
| 18 | Computing load supplied through a UPS, plus auxiliary admittance |

## Bus 18 model

The data center replaces load ID 1 once, after the power flow. Its initial demand is 158 MW and 30 MVAr. The UPS branch draws 128 MW at a constant workload of 0.8 pu. A separate admittance draws 30 MW and 30 MVAr at the solved voltage. Auxiliary demand varies with voltage squared and remains connected on battery. Other network loads use constant admittances.

The UPS uses a balanced [data center RMS model](https://github.com/xingyuz-phd/Data-Center-Analytical-Dynamic-Model/tree/2187a06690e249c3783ce97b5204e456bf79ea7e/RMS). Its grid current follows the positive-sequence terminal voltage angle. The model omits switching ripple, negative sequence and individual auxiliary motor dynamics.

## Where to make changes

| File | Responsibility |
| --- | --- |
| [`systemConfig`](../../systemConfig.m) | Choose a study and variant, set the contingency and return conditions |
| [`mixedConfig39`](mixedConfig39.m) | Shared operating point, converter assignments and tuning |
| [`operatingPoint`](+pnnl39/operatingPoint.m) | Load network data, solve the power flow and initialize the site |
| [`makeCase39`](makeCase39.m) | Assemble device ports, apply the shunt and remove line 3–4 at clearing for bus 3 studies |
| [`runDescriptor39`](runDescriptor39.m) | Integrate the assembled model and return the local device records |
| [`channels`](+pnnl39/channels.m) | Convert terminal currents and local states to study channels |

Use `r.busIDs` to select voltage columns and `r.genBus` to select generator columns. `r.site.P` and `r.site.Q` are positive for consumption. Generator powers use the opposite sign convention.
