% MatDynPower
%
% Setup and simulation
%   systemConfig     - Select a mixed 39-bus VRT study and variant.
%   runBenchmark     - Simulate and assess a pair or custom configurations.
%   plotBenchmark    - Compare rotor separation and data center response.
%   setupMatDynPower - Add framework packages and the 39-bus studies.
%   mdp.assemble     - Assemble the descriptor mass matrix and port connections.
%   mdp.simulate     - Integrate a case and return bus and device trajectories.
%   mdp.residual     - Evaluate the assembled descriptor residual.
%
% Study functions (after setupMatDynPower)
%   mixedConfig39    - Configure the Bus 2 envelope and return policies.
%   makeCase39       - Assemble a configured network and its scheduled events.
%   runDescriptor39  - Integrate and report study channels on a chosen grid.
%   assessMixed39    - Classify a recorded response.
%   smallSignal39    - Linearize the mixed system at the online equilibrium.
