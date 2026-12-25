function testSyncedVrt(reference)
%TESTSYNCEDVRT Check the sampled meter, hysteresis-free tables and timers.
% setupMatDynPower; addpath('tests'); testSyncedVrt
% Optional external comparison: put the published Main-v2 dc_vrt.m on the
% path, then call testSyncedVrt(@dc_vrt). No network or EMT file is needed.
    md=devices.dataCenter(); p=md.parameters(60);
    cfg=pnnl39.config('matched'); r=md.syncedRelay(); dt=r.detector.step;
    make=@(a) md.fromOperatingPoint('dc',18,1,p,160,100,cfg.work,a,[]);
    d=make(r);
    assert(isequaln(cfg.site.relay,r) && d.tickStep==.0005);
    assert(isempty(d.guards(0,d.x0,1,d.context)) && isinf(d.nextTickEvent(d.context)));
    legacy=pnnl39.config('matched','legacy');
    assert(~isfield(make(legacy.site.relay),'tick'));
    scheduled=md.fromOperatingPoint('dc',18,1,p,160,100,cfg.work,r,[1 1;2 0]);
    assert(~isfield(scheduled,'tick'));
    [lo,hi]=md.envelopeAt(r,[0 dt .5 .5+dt 1 1+dt 1.5 1.5+dt 2 3]);
    assert(isequal(lo,[.5 .5 .5 .7 .7 .7 .7 .9 .9 .9]));
    assert(isequal(hi,[1.3 1.2 1.2 1.2 1.2 1.1 1.1 1.1 1.1 1.1]));

    % The source sag is specified in unshifted simulation time. Check all
    % outputs independently of where the DAE solver divides its segments.
    t=(0:dt:10).';
    v=interp1([0 2 2.055 2.5 3.6 10],[1 1 .45 .45 1 1],t,'linear');
    [z,c]=replay(d,t,v,numel(t));
    [w,b]=replay(d,t,v,137);
    assert(max(abs(z(:)-w(:)))<1e-11);
    assert(isequal({c.vrtLog.event},{b.vrtLog.event}));
    assert(isequal([c.vrtLog.time],[b.vrtLog.time]));
    assert(abs(eventTime(c,'backup')-2.2595)<1e-12);
    assert(abs(eventTime(c,'recovery')-3.5085)<1e-12);
    assert(abs(eventTime(c,'online')-(3.5085+1.000246))<1e-12);
    assert(abs(max(z(:,8))-.5)<1e-12);
    if nargin
        checkReference(reference,t,v,z,c);
    end
    t=(5.5:dt:8.5).'; v=ones(size(t)); v(t>=6)=.65;
    [z,c]=replay(d,t,v,253);
    assert(abs(eventTime(c,'request start')-6.5055)<1e-12);
    assert(abs(eventTime(c,'backup')-6.7055)<1e-12);
    assert(isequal(z(end,5:6),[.9 1.1]) && z(end,4)>2);
    if nargin, checkReference(reference,t,v,z,c); end

    % No meter smoothing here, to isolate the exact control-tick boundaries.
    a=r; a.detector.window_s=0; a.enable=0; a.reconnect=.2;
    t=(0:dt:2).'; v=ones(size(t));
    v(t>=.05 & t<.25)=.4; % cancellation on the precise deadline
    v(t>=.4 & t<.7)=.4; v(t>=.7 & t<.8)=.92;
    v(t>=.95 & t<1)=.94;
    [base,open]=replay(make(a),t,v,71);
    a.reconnectBand=[.95 1.05];
    [gate,closed]=replay(make(a),t,v,101);
    assert(isequal(base(:,1:7),gate(:,1:7)));
    assert(abs(eventTime(open,'backup')-.6)<1e-12);
    assert(abs(eventTime(open,'recovery')-.9)<1e-12);
    assert(abs(eventTime(closed,'return reset')-.95)<1e-12);
    assert(abs(eventTime(closed,'recovery')-1.2)<1e-12);
    assert(gate(t==1,8)==0 && abs(max(gate(:,8))-.2)<1e-12);
    a.reconnectBand=[]; a.returnGate=@(~,u,x) min([u-.95,1.05-u,x(1)]);
    [custom,cc]=replay(make(a),t,v,191);
    assert(isequal(custom,gate) && isequal([cc.vrtLog.time],[closed.vrtLog.time]));

    % Single-tick public API and control batches must observe the same RMS
    % reading across a jump, including the first interpolated meter sample.
    t=(1:dt:1.03).'; v=ones(size(t)); v(3:end)=.3;
    [~,~,z]=d.tick(t,v,[],d.context);
    m=md.mode(); x=d.x0(1:9);
    for j=1:numel(t)
        [m,x]=md.supervisor(t(j),v(j),x,p,m,r,[]);
        assert(abs(m.monitor.measured-z(j,3))<1e-11);
        assert(isfinite(m.requestSince)==logical(z(j,7)));
    end
    [z,c]=oneBus(md,p,cfg);
    if nargin, checkReference(reference,z(:,1),z(:,2),z,c); end
    fprintf('Sampled VRT passed. Sag trip 2.2595 s, recovery 3.5085 s.\n');
end

function [z,c]=oneBus(md,p,cfg)
% Exercise the real DAE solver, including scheduled voltage jumps sampled
% on the right. Its 25 ms output grid skips 49 out of 50 control ticks.
    dc=md.fromOperatingPoint('dc',18,1,p,1,100,cfg.work,cfg.site.relay,[]);
    src=devices.voltageSource('source',18,1+1e-5*dc.x0(10),.001);
    g.busIDs=18; g.V0=1; g.Y=0;
    g.devices={dc,src,devices.admittance('aux',18,0)};
    g.events=struct('time',{2,2.55},'apply',{@sourceChange,@sourceChange});
    out=mdp.simulate(g,0:.025:5,struct('MaxStep',.04));
    s.config=cfg; s.genBus=[]; s.genIndices=[]; s.kind={}; s.inertia=[];
    s.baseHz=60; s.systemMVA=100; s.siteMVA=1; s.siteIndex=1; s.auxIndex=3;
    out=pnnl39.channels(out,s);
    z=out.site.vrtTrace; c=out.devices{1}.context{end};
    assert(isequal(size(z),[10001 8]) && out.maxAlgebraicResidual<1e-7);
    assert(max(abs(out.site.vrtVoltage-z(1:50:end,3)))<1e-12);
    assert(abs(eventTime(c,'backup')-2.2155)<1e-12);
    assert(abs(eventTime(c,'recovery')-3.056)<1e-12);
    assert(eventTime(c,'online')>4 && out.site.mode(end)==0);
    assert(z(4001,2)<.46 && z(5101,2)>.99);
    assert(abs(max(out.site.returnTimer)-.494)<1e-12);
end

function [g,states]=sourceChange(t,g,states)
    if t<2.5, g.devices{2}.context.E=.45;
    else, g.devices{2}.context.E=1; end
end

function [z,c]=replay(d,t,v,block)
    c=d.context; x=d.x0; k=1; z=zeros(numel(t),8);
    while k<=numel(t)
        j=k:min(k+block-1,numel(t));
        finish=d.nextTickEvent(c);
        j=j(t(j)<finish);
        if isempty(j)
            [x,c,changed]=d.settle(finish,x,v(k),c);
            assert(changed && strcmp(c.mode.name,'online'));
            continue
        end
        [c,at,w]=d.tick(t(j),v(j),repmat(x,1,numel(j)),c);
        z(k:k+size(w,1)-1,:)=w; k=k+size(w,1);
        if ~isempty(at)
            assert(at==w(end,1));
            if strcmp(c.mode.name,'backup')
                % A fixed discharge current gives an off-grid ramp end.
                x(6)=.500123/c.p.ki(2);
            end
            [x,c]=d.transition(8,at,x,w(end,2),c);
            assert(x(5)==0 && x(6)==0);
        end
    end
end

function t=eventTime(c,name)
    t=[c.vrtLog(strcmp({c.vrtLog.event},name)).time];
    t=t(:);
end

function checkReference(fun,t,v,z,c)
    ref=fun(t,v,struct('window_s',1/60,'samples',64));
    a=[ref.voltage ref.tau ref.low ref.high ref.request];
    diffTrace=abs(a-z(:,3:7));
    assert(max(diffTrace(:))<1e-11);
    assert(isequal(ref.trip(:),eventTime(c,'backup')));
    assert(isequal(ref.reconnect(:),eventTime(c,'recovery')));
end
