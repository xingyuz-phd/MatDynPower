function exportMatDynPower(outputDir)
%EXPORTMATDYNPOWER Write descriptor trajectories for the independent ANDES comparison.
% Units: time in s, V in pu, machine electrical rotor frequency in Hz and
% generator terminal injections P/Q in MW/MVAr. Samples at switches are post-event.
    root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
    addpath(root,fullfile(root,'examples','case39'));
    if ~isfolder(outputDir)
        [ok,msg]=mkdir(outputDir);
        assert(ok,'Cannot create output directory: %s',msg);
    end
    c=pnnl39.config('baseline');
    c.faultBus=16; c.faultOhms=0.1i; c.tripBus=32;
    c.on=1; c.off=1.1; c.stop=3;
    times=(0:600).'/200;
    opts=struct('RelTol',2e-7,'AbsTol',1e-9,'MaxStep',0.005);
    for name={'fault','trip'}
        c.event=name{1};
        [r,study]=runDescriptor39(c,times,opts);
        assert(isempty(study.siteIndex) && numel(r.busIDs)==39 && numel(r.genBus)==10);
        [buses,bi]=sort(r.busIDs(:));
        [gens,gi]=sort(r.genBus(:));
        assert(isequal(buses,(1:39).') && isequal(gens,(30:39).'));
        numbers=[r.t,abs(r.V(:,bi)),r.f(:,gi),r.Pgen(:,gi),r.Qgen(:,gi)];
        assert(size(numbers,1)==numel(times) && all(isfinite(numbers(:))));
        names=["time",compose("V%d",buses).',compose("F%d",gens).', ...
            compose("P%d",gens).',compose("Q%d",gens).'];
        writetable(array2table(numbers,'VariableNames',cellstr(names)), ...
            fullfile(outputDir,[c.event '.csv']));
        fprintf('%s: %d samples, V18(0)=%.9f pu, P32(0)=%.6f MW, Q32(0)=%.6f MVAr.\n', ...
            c.event,numel(times),abs(r.V(1,r.busIDs==18)), ...
            r.Pgen(1,r.genBus==32),r.Qgen(1,r.genBus==32));
    end
end
