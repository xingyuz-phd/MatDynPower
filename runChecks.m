function runChecks(fullStudy)
%RUNCHECKS Run framework, device and example regression checks.
%   runChecks(true) also runs the 30 s data-center case and source comparisons.
    if nargin==0, fullStudy=false; end
    root = setupMatDynPower();
    addpath(fullfile(root,'tests'));
    checkEntryPoints();
    checkDescriptor();
    checkDeviceDefinitions();
    checkMultipleSites();
    checkDescriptor39(fullStudy);
    case39legacy.numericalChecks(fullStudy);
end
