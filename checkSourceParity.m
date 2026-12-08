function checkSourceParity(varargin)
% Compatibility entry point for the original 39-bus study.
    addpath(fullfile(fileparts(mfilename('fullpath')),'examples','case39'));
    case39legacy.sourceParity(varargin{:});
end
