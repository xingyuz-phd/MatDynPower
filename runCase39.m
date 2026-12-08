function out = runCase39(varargin)
% Compatibility entry point for the original 39-bus study.
    addpath(fullfile(fileparts(mfilename('fullpath')),'examples','case39'));
    out = case39legacy.simulateReference(varargin{:});
end
