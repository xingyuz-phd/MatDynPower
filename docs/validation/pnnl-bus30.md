# Bus 30 active-power waveforms

The figure shows generator terminal active power in MW for the original PNNL 39-bus case. The upper panels show the Bus 16 fault. The lower panels show the Bus 32 generator trip.

![Bus 30 active power during the fault and trip, shown over early and extended time windows.](figures/pnnl-bus30.png)

The solid blue line shows MatDynPower v1.0.0, and the dashed orange line shows an ANDES-aligned MatDynPower run. Open circles mark values digitized where the PSS/E trace is visible in PNNL’s published figures. The CSV includes the time, the visible pixel range in MW and the simulation values at those times. [Full-size figure](figures/pnnl-bus30.png) · [Waveform data](data/pnnl-bus30.csv)

| Disturbance | PNNL timing |
| --- | --- |
| Three-phase fault at Bus 16 | Apply the shunt through `j0.1` ohm at 5.0 s and clear it at 5.1 s |
| Generator trip at Bus 32 | Disconnect unit 1 at 5.0 s |

[PNNL PSS/E script](https://github.com/pnnltestsystem/Enhanced-IEEE-39-Bus-System-with-Inverter-based-Resources-on-Multi-Time-Scale-Platforms/blob/f187cc4980bff013f2582a2c1caaa4ab1bec6abc/Enhanced%20IEEE%2039-Bus%20System/PSSE/Disturbance.py) · [Fault figure](https://github.com/pnnltestsystem/Enhanced-IEEE-39-Bus-System-with-Inverter-based-Resources-on-Multi-Time-Scale-Platforms/blob/f187cc4980bff013f2582a2c1caaa4ab1bec6abc/Enhanced%20IEEE%2039-Bus%20System/BusFault/ActivePower_Busfault.png) · [Trip figure](https://github.com/pnnltestsystem/Enhanced-IEEE-39-Bus-System-with-Inverter-based-Resources-on-Multi-Time-Scale-Platforms/blob/f187cc4980bff013f2582a2c1caaa4ab1bec6abc/Enhanced%20IEEE%2039-Bus%20System/GenTrip/ActivePower_gentrip.png)
