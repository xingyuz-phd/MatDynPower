function out = case39Config(varargin)
% Compatibility entry point for the original 39-bus study.
    addpath(fullfile(fileparts(mfilename('fullpath')),'examples','case39'));
    out = pnnl39.config(varargin{:});
end
