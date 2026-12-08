function smokeSimulinkBranch(whichCase)
% One-off build experiment on the isolated Simulink smoke branch.
    setupMatDynPower();
    folder = fullfile(pwd,'smoke-models');
    if ~isfolder(folder), mkdir(folder); end
    switch whichCase
        case 'feeder'
            [model,p] = makeTwoBus();
            times = [0 .03 .145 .15 .151 .25 .399 .4 .401 .5]';
            name = 'TwoBusFeeder';
            faultRow = [];
        case 'raw'
            c = pnnl39.config('matched');
            model = mdp.importCase(c.raw,c.dyr);
            model = mdp.addBusFault(model,16,0.1i,.03,.055);
            times = [0 .01 .025 .03 .031 .04 .054 .055 .056 .065 .08]';
            name = 'ImportedBusFault';
            faultRow = find(model.busIDs==16);
        otherwise
            error('smoke:Case','Unknown smoke case.');
    end
    opts = struct('RelTol',1e-6,'AbsTol',1e-8,'MaxStep',0.004);
    file = fullfile(folder,[name '.slx']);
    mdl = mdp.buildSimulink(model,times,file,opts);
    close_system(mdl,0);
    load_system(file);
    cleanup = onCleanup(@() close_system(mdl,0)); %#ok<NASGU>
    out = sim(mdl);
    reference = mdp.simulate(model,times,opts);
    a = mdp.assemble(model);
    sample = out.yout.getElement(1).Values;
    currents = out.yout.getElement(2).Values;
    tLogged = sample.Time(:);
    z = reshape(sample.Data,numel(tLogged),[]);
    assert(size(z,2)==numel(a.z0) && all(isfinite(z(:))),'Descriptor output is incomplete.');
    assert(all(isfinite(currents.Data(:))),'Nonfinite port current.');
    % Capture the right-hand sample where the engine records both sides of a hit.
    index = zeros(size(times));
    for k=1:numel(times)
        hit=find(abs(tLogged-times(k))<1e-9,1,'last');
        assert(~isempty(hit),'Missing requested output time %.8g.',times(k));
        index(k)=hit;
    end
    voltage = complex(z(index,a.vr),z(index,a.vi));
    % Compare away from instantaneous jumps. The samples just after switching
    % exercise the post-event topology and avoid solver-specific logging conventions.
    if isempty(faultRow)
        away = ~ismember(times,[p.demandTime,p.shuntTime]);
        g = p.gInitial + (p.gFinal-p.gInitial)*(1-exp(-max(0,times-p.demandTime)/p.tau));
        y = g + p.shunt*(times>=p.shuntTime);
        expected = p.sourceVoltage./(1+(p.sourceZ+p.lineZ)*y);
        analytical = max(abs(voltage(away,2)-expected(away)));
        assert(analytical<1e-4,'Two-bus analytical error = %g pu.',analytical);
    else
        away = ~ismember(times,[.03,.055]);
        during = abs(voltage(times==.04,faultRow));
        before = abs(voltage(times==.025,faultRow));
        after = abs(voltage(times==.056,faultRow));
        assert(during < .1*before && after > 2*during,'Fault/clearing not observed at Bus 16.');
    end
    err = max(abs(voltage(away,:)-reference.V(away,:)),[],'all');
    fprintf('%s: %d buses, %d time samples; peak sampled voltage difference %.6g pu.\n', ...
        name,numel(a.vr),nnz(away),err);
    assert(err<2e-3,'MATLAB/Simulink difference = %g pu.',err);
end
