function out = case39Config(varargin)
% CASE39CONFIG Return the configuration for a PNNL example preset.
    addpath(fullfile(fileparts(mfilename('fullpath')),'examples','case39'));
    out = pnnl39.config(varargin{:});
end
