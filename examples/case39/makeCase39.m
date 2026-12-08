function [model,study] = makeCase39(c)
%MAKECASE39 Import an example into the general MatDynPower device/port format.
% [model,study] = makeCase39('matched') or makeCase39(case39Config('emt')).
    if nargin==0, c='matched'; end
    if ~isstruct(c), c=pnnl39.config(c); end
    s=pnnl39.operatingPoint(c); net=s.net;
    skipLoad=[];
    if s.enabled
        skipLoad=find([net.loads.i]==s.k & strcmp({net.loads.id},c.site.id));
    end
    model=psio.modelFromOperatingPoint(net,s.Ynetwork,s.V0,s.x0,s.sys,skipLoad);
    study.config=c; study.systemMVA=net.sbase; study.baseHz=net.f0;
    study.genBus=net.busIDs(s.sys.genBus);
    study.genIndices=(1:s.sys.ng).';
    study.siteIndex=[]; study.auxIndex=[];
    study.siteMVA=s.siteMVA; study.originalLoad=s.originalMVA;
    if s.enabled
        bus=c.site.bus;
        study.auxIndex=numel(model.devices)+1;
        model.devices{end+1}=devices.admittance('site_auxiliary',bus,s.auxY);
        model.devices{end}.kind='auxiliary';
        model.devices{end}.sourceId=c.site.id;
        study.siteIndex=numel(model.devices)+1;
        model.devices{end+1}=devices.dataCenter('site_computing',bus,s.xdc,s.data, ...
            s.siteMVA,net.sbase,c.work,c.site.relay,c.site.modeSchedule);
        model.devices{end}.kind='dataCenter';
        model.devices{end}.sourceId=c.site.id;
    end
    switch c.event
        case 'fault'
            model=mdp.addBusFault(model,c.faultBus,c.faultOhms,c.on,c.off);
            model.events=model.events([model.events.time]<=c.stop);
        case 'trip'
            k=find(study.genBus==c.tripBus);
            if numel(k)~=1, error('case39:Trip','Trip bus must identify one generator.'); end
            model.events=addEvent(model.events,c.on,'generator trip', ...
                struct('type','deviceTrip','deviceIndex',study.genIndices(k),'bus',c.tripBus),c.stop);
        case 'none'
            % No network event.
        otherwise
            error('case39:Event','Unknown disturbance %s.',c.event);
    end
    if s.enabled
        % Explicit breakpoints keep the adaptive solver from stepping over
        % forcing discontinuities; voltage and device states remain coupled.
        w=c.work;
        points=[w.rampAt; w.rampAt+w.rampTime];
        if ~isempty(c.site.relay)
            points(end+1,1)=c.site.relay.enable;
        end
        if isfinite(w.waveAt) && w.waveAt<=c.stop
            if w.frequency<=0 || w.duty<=0 || w.duty>=1
                error('case39:Workload','Require positive frequency and a duty fraction between 0 and 1.');
            end
            cycle=(0:ceil((c.stop-w.waveAt)*w.frequency)).';
            gap=(1-w.duty)/2;
            points=[points; w.waveAt+0.001; w.waveAt+(cycle+gap)/w.frequency; ...
                w.waveAt+(cycle+1-gap)/w.frequency];
        end
        if ~isempty(c.site.modeSchedule)
            points=[points; c.site.modeSchedule(:,1)];
        end
        points=unique(points(isfinite(points) & points>=0 & points<=c.stop));
        for k=1:numel(points)
            model.events=addEvent(model.events,points(k),'input breakpoint',struct('type','breakpoint'),c.stop);
        end
    end
    [~,order]=sort([model.events.time]);
    model.events=model.events(order);
end

function events=addEvent(events,t,label,action,stop)
    if ~isfinite(t) || t<0, error('case39:Event','Event time must be finite and nonnegative.'); end
    if t<=stop
        events(end+1)=struct('time',t,'name',label,'action',action);
    end
end
