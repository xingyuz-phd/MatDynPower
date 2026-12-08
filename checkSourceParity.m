function checkSourceParity(varargin)
% CHECKSOURCEPARITY Compare the historical reference with the supplied MATLAB script.
    addpath(fullfile(fileparts(mfilename('fullpath')),'examples','case39'));
    case39legacy.sourceParity(varargin{:});
end
