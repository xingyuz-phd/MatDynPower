% MatDynPower
%
% Setup and simulation
%   systemConfig      - Select a mixed 39-bus VRT study and variant.
%   runBenchmark      - Simulate and assess a pair or custom configurations.
%   setupMatDynPower  - Add framework packages and the 39-bus studies.
%   mdp.assemble      - Assemble the descriptor mass matrix and port connections.
%   mdp.simulate      - Integrate a case and return bus and device trajectories.
%   mdp.residual      - Evaluate the assembled descriptor residual.
%
% Figures
%   plotBenchmark     - Inspect recorded runs or simulate and export a named pair.
%   renderBenchmark39 - Write report PDFs for an existing preset pair.
%   plotBenchmark(q) displays one interactive figure for recorded runs.
%   plotBenchmark(q,folder) exports the recorded pair without simulating.
%   plotBenchmark() exports voltageBand under results/voltageBand.
%   plotBenchmark('reconnectionDelay') and plotBenchmark('envelope') export
%   the other two studies to their corresponding directories under results.
%
% Study functions (after setupMatDynPower)
%   mixedConfig39     - Configure the bus 2 envelope and return policies.
%   makeCase39        - Assemble a configured network and its scheduled events.
%   runDescriptor39   - Integrate and report study channels on a chosen grid.
%   assessMixed39     - Classify a recorded response.
%   smallSignal39     - Linearize the mixed system at the online equilibrium.
