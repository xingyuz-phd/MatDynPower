% MatDynPower
% Version 1.0.0  08-Dec-2026
%
% Setup and simulation
%   setupMatDynPower - Add framework packages and example entry points to the path.
%   mdp.assemble     - Assemble the descriptor mass matrix and port connections.
%   mdp.simulate     - Integrate a case and return bus and device trajectories.
%   mdp.residual     - Evaluate the assembled descriptor residual.
%
% Examples (after setupMatDynPower)
%   makeTwoBus       - Build a feeder with two scheduled events.
%   runTwoBus        - Run the feeder and optionally plot its response.
%   makeCase39       - Build the PNNL example with the selected load preset.
%   runDescriptor39  - Run the descriptor example and report study channels.
%
% Regression and reference
%   runChecks        - Run quick or full MATLAB regression checks.
%   runCase39        - Run the historical fixed-step reference implementation.
%   checkSourceParity - Compare the legacy implementation with the source script.
