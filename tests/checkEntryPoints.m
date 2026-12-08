function checkEntryPoints()
%CHECKENTRYPOINTS Exercise the documented v1 startup and examples outside the checkout.
    previous = pwd;
    restoreFolder = onCleanup(@() cd(previous)); %#ok<NASGU>
    cd(tempdir);
    setupMatDynPower();

    feeder = runTwoBus(false);
    assert(isequal(feeder.busIDs,[101; 37]));
    switches = cell2mat(feeder.eventLog(:,1));
    assert(numel(switches)==2 && max(abs(switches-[0.15; 0.4]))<1e-9);

    config = pnnl39.config('matched');
    [r,study] = runDescriptor39(config,[0; 0.05; 0.10]);
    assert(~isempty(study.siteIndex) && abs(r.site.P(1)-158)<1e-6);
    assert(abs(r.site.Q(1)-30)<1e-6 && all(isfinite(r.V(:))));
    fprintf('Documented entry points and example data paths passed.\n');
end
