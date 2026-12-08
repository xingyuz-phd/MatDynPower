function numericalChecks(fullStudy)
% Numerical regressions for the input dataset, coupling, devices and event logic.
    if nargin==0, fullStudy=false; end
    c=case39legacy.config('baseline'); s=case39legacy.initialize(c);
    assert(isequal([numel(s.V0),s.sys.ng,numel(s.net.loads),numel(s.net.branches),numel(s.net.xfmrs)],[39,10,19,34,12]));
    k=find(s.net.busIDs==18); k16=find(s.net.busIDs==16);
    v0=abs(s.V0(k)); closeTo(v0,1.03082655533526,1e-9);
    closeTo(angle(s.V0(k))*180/pi,-8.230387148716,1e-8);
    c.event='fault'; c.on=0; c.off=c.dt; c.stop=2*c.dt; c.stride=1;
    y=case39legacy.simulateReference(c);
    closeTo(abs(y.V(1,k16)),0.00701643816,2e-9); closeTo(abs(y.V(1,k)),0.34504386485,2e-9);
    c.event='trip'; y=case39legacy.simulateReference(c); j=find(y.genBus==32);
    assert(y.Eterm(1,j)==0 && y.Pgen(1,j)==0 && y.Qgen(1,j)==0);
    c=case39legacy.config('matched'); c.event='none'; c.stop=0.025; c.stride=1;
    r=case39legacy.simulateReference(c); closeTo(r.initial.siteMVA,157.50800019445,5e-7);
    assert(r.initial.dcRate<1e-8 && r.initial.machineRate<1e-7);
    assert(r.initial.voltageResidual<1e-9 && r.maxPortResidual<1e-10);
    closeTo(r.site.P,158,1e-6); closeTo(r.site.Q,30,1e-6);
    assert(max(max(abs(r.V-r.initial.V.')))<1e-8);
    % Isolated paper model, stiff 1.0308265553 pu source, 0.8 -> 1.0 workload.
    computingModel=devices.dataCenter();
    p=computingModel.parameters(60); m=computingModel.mode(); z=computingModel.initial(p,v0,0.8); dt=0.0005;
    for j=1:40
        t=(j-1)*dt; d1=computingModel.stateRates(t,z,p,v0,1,m);
        d2=computingModel.stateRates(t+dt,z+dt*d1,p,v0,1,m); z=z+dt*(d1+d2)/2;
    end
    [~,a]=computingModel.stateRates(0.02,z,p,v0,1,m);
    closeTo(r.initial.siteMVA*a.pGrid,136.0144452885,2e-6);
    closeTo(a.volts([1 3 4]),[0.993501842203;0.949851103374;0.960310256658],1e-9);
    w=c.work; closeTo(computingModel.workload(20.15,w),0.24,1e-12); closeTo(computingModel.workload(20.50,w),1.04,1e-12);
    % Fault driven by solved network voltage. Shortened timers for this check.
    c.event='fault'; c.on=0.020; c.off=0.070; c.stop=0.16; c.site.relay.enable=0;
    c.site.relay.delay=0.008; c.site.relay.reconnect=0.03;
    r=case39legacy.simulateReference(c); on=r.site.mode==1;
    assert(any(on) && any(r.site.mode==3)); closeTo(r.site.itMW(on),0,1e-9);
    assert(r.maxPortResidual<1e-10 && all(isfinite(r.V(:))));
    mb=computingModel.mode(); mb.name='backup'; z=computingModel.initial(p,v0,0.8); z(6)=0.1;
    [mb,z]=computingModel.supervisor(1,v0,z,p,mb,c.site.relay,[1 2]);
    assert(strcmp(mb.name,'bypass') && z(6)==0);
    % Exercise direct bypass admittance and scheduled return with active machines.
    c.event='none'; c.site.modeSchedule=[0.01 2; 0.03 0]; c.stop=0.05;
    r=case39legacy.simulateReference(c); assert(any(r.site.mode==2) && r.site.mode(end)==0);
    assert(r.maxPortResidual<1e-10 && all(r.site.states(:,1)>0));
    for name={'emt','nameplate'}
        q=case39legacy.config(name{1}); q.stop=0.002; v=case39legacy.simulateReference(q);
        assert(v.initial.voltageResidual<1e-8 && v.initial.dcRate<1e-8);
        assert(v.initial.replacedMW<158 && v.initial.replacedMW>0);
    end
    if fullStudy
        case39legacy.sourceParity();
        q=case39legacy.config('emt'); y=case39legacy.simulateReference(q);
        assert(y.t(end)==q.stop && any(y.site.mode==1) && max(y.site.work)>1 && ...
            all(isfinite(y.V(:))) && y.maxPortResidual<1e-9);
        fprintf('EMT-timing case: %.0f s, min Bus 18 voltage %.5f pu, peak site demand %.3f MW.\n', ...
            y.t(end),min(abs(y.V(:,y.busIDs==18))),max(y.site.P));
    end
    fprintf('MatDynPower checks passed.\n');
end

function closeTo(x,target,tol)
    err=max(abs(x(:)-target(:)));
    assert(isfinite(err) && err<=tol,'Absolute error %.12g exceeds tolerance %.12g.',err,tol);
end
