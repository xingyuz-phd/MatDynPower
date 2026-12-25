function results = runBenchmark(study,options,profile)
%RUNBENCHMARK Run a pair, one edited config, or a cell of configs.
% results = runBenchmark('voltageBand'); plotBenchmark(results)
% original = runBenchmark('voltageBand',struct(),'originalFault');
% legacy = runBenchmark('voltageBand',struct(),'legacy');
% results = runBenchmark({systemConfig('envelope','AB'),systemConfig('envelope','BA')});
% results(k).r holds physical channels. results(k).summary holds the verdict.
% Options are passed to mdp.simulate. Set Progress=true for segment messages.
    setupMatDynPower();
    if nargin<1, study='voltageBand'; end
    if nargin<2, options=struct; end
    if nargin<3, profile='synced'; end
    if ~isfield(options,'RelTol'), options.RelTol=3e-6; end
    if ~isfield(options,'AbsTol'), options.AbsTol=3e-8; end
    if ~isfield(options,'MaxStep'), options.MaxStep=.02; end
    if isstruct(study)
        cases={study};
    elseif iscell(study)
        cases=study;
    else
        cases={systemConfig(study,'A',profile),systemConfig(study,'B',profile)};
    end
    assert(~isempty(cases),'Provide at least one configuration.');
    results=repmat(struct('r',[],'summary',[]),1,numel(cases));
    for k=1:numel(cases)
        c=cases{k};
        % Pre-screen early loss in the two benchmark disturbances. A
        % short run cannot establish stability. For a long waiting
        % interval or a voltage gate, integrate directly to the horizon.
        first=c.stop; step=.005;
        if strcmp(c.event,'fault')
            relay=c.site.relay;
            if c.faultBus==2
                step=.01;
                if strcmpi(c.policy(1),'A')
                    first=c.on+2.8;
                    if isfield(relay,'detector'), first=c.on+2.45; end
                end
            elseif relay.reconnect<=.2 && isempty(relay.reconnectBand) && ...
                    (~isfield(relay,'detector') || isfield(c,'openLine'))
                first=c.on+3;
            end
        end
        for h=unique([min(c.stop,max(first,c.off)),c.stop])
            if strcmp(c.event,'none')
                grid=unique([0:step:h,h]);
            else
                grid=unique([0:.25:min(c.on,h),c.on:step:h,c.on,c.off,h]);
            end
            grid=grid(grid<=h); grid=grid([diff(grid)>1e-10 true]);
            r=runDescriptor39(c,grid(:),options);
            r.solverOptions=options;
            summary=assessMixed39(r);
            if any(strcmp(summary.status,{'unstable','numerical'})), break; end
        end
        fprintf('Run %d of %d, %s at %.3f s. %s\n',k,numel(cases),summary.status,r.t(end),summary.reason);
        results(k).r=rmfield(r,'devices');
        results(k).summary=summary;
    end
end
