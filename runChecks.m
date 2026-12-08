function runChecks(fullStudy)
% Exercise the descriptor interface, example studies, and historical reference.
    if nargin==0, fullStudy=false; end
    root=fileparts(mfilename('fullpath'));
    addpath(fullfile(root,'tests'),fullfile(root,'examples','twoBus'), ...
        fullfile(root,'examples','case39'));
    checkDescriptor();
    checkDeviceDefinitions();
    checkMultipleSites();
    checkDescriptor39(fullStudy);
    case39legacy.numericalChecks(fullStudy);
end
