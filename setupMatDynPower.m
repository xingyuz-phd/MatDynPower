function root = setupMatDynPower()
%SETUPMATDYNPOWER Add the framework and 39-bus studies to this session.
%   Run setupMatDynPower from the repository root after downloading the code.
%   ROOT = setupMatDynPower() also returns the absolute repository path.
    root = fileparts(mfilename('fullpath'));
    addpath(root, fullfile(root, 'examples', 'case39'));
end
