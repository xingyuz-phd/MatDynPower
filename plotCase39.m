function plotCase39(varargin)
% PLOTCASE39 Plot a result from the historical PNNL reference study.
    addpath(fullfile(fileparts(mfilename('fullpath')),'examples','case39'));
    case39legacy.plotReference(varargin{:});
end
