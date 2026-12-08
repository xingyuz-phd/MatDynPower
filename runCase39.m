function out = runCase39(varargin)
% RUNCASE39 Run the historical fixed-step PNNL reference implementation.
    addpath(fullfile(fileparts(mfilename('fullpath')),'examples','case39'));
    out = case39legacy.simulateReference(varargin{:});
end
