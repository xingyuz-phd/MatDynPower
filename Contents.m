% MatDynPower
% Version 1.0.0  08-Dec-2026
%
% Setup and simulation
%   setupMatDynPower - Add framework packages and example entry points to the path.
%   mdp.assemble     - Assemble the descriptor mass matrix and port connections.
%   mdp.simulate     - Integrate a case and return bus and device trajectories.
%   mdp.residual     - Evaluate the assembled descriptor residual.
%   mdp.importCase   - Build a descriptor model from supported RAW/DYR records.
%   mdp.addBusFault  - Schedule a balanced bus fault with impedance in ohms.
%   mdp.buildSimulink - Generate an executable Simulink model for a study.
%
% Examples (after setupMatDynPower)
%   makeTwoBus       - Build a feeder with two scheduled events.
%   runTwoBus        - Run the feeder and optionally plot its response.
%   makeCase39       - Build the PNNL example with the selected load preset.
%   buildCase39Fault - Generate a Simulink fault study with the Bus 18 UPS held online.
%   runDescriptor39  - Run the descriptor example and report study channels.
%
% Historical reference
%   runCase39        - Run the historical fixed-step reference implementation.
