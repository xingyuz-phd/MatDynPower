function checkMultipleSites()
% Independent UPS instances with different modes, sharing a coupled network.
    computingModel=devices.dataCenter();
    p=computingModel.parameters(60); systemMVA=100; bases=[35 52]; demand=[0.6 0.9];
    zSource=0.01+0.1i; buses=[11;205];
    model.busIDs=buses; model.Y=sparse(2,2); model.V0=ones(2,1);
    model.devices={devices.branch('Tie line',buses(1),buses(2),0.02+0.12i)};
    for k=1:2
        w=struct('start',demand(k),'base',demand(k),'rampAt',0,'rampTime',1, ...
            'frequency',1,'duty',0.5,'amplitude',0,'waveAt',Inf);
        schedule=[]; if k==1, schedule=[0.015 1]; end
        site=computingModel.fromOperatingPoint(sprintf('UPS %d',k),buses(k),model.V0(k), ...
            p,bases(k),systemMVA,w,[],schedule);
        [~,injected]=site.evaluate(0,site.x0,model.V0(k),site.context);
        E=model.V0(k)-zSource*injected;
        src=devices.voltageSource(sprintf('Source %d',k),buses(k),E,zSource);
        model.devices(end+1:end+2)={src,site};
    end
    r=mdp.simulate(model,[0;0.01;0.016;0.03],struct('MaxStep',0.002));
    assert(max(abs(r.V(1,:)-1))<1e-8);
    assert(strcmp(r.devices{3}.context{end}.mode.name,'backup'));
    assert(strcmp(r.devices{5}.context{end}.mode.name,'online'));
    assert(abs(r.devices{3}.current(end))<1e-7 && abs(r.devices{5}.current(end))>0.1);
    assert(abs(r.V(end,2)-1)>1e-5 && r.maxAlgebraicResidual<1e-7);
    fprintf('Two independent data centers passed the network and mode-isolation checks.\n');
end
