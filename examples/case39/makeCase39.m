function [model,study] = makeCase39(c)
%MAKECASE39 Import an example into the general MatDynPower device/port format.
% [model,study] = makeCase39('matched') or makeCase39(case39Config('emt')).
    if nargin==0, c='matched'; end
    if ~isstruct(c), c=pnnl39.config(c); end
    s=pnnl39.operatingPoint(c); net=s.net;
    model.busIDs=net.busIDs;
    model.Y=sparse(s.Ynetwork);              % passive branches and transformers
    model.V0=s.V0;
    model.devices={};
    study.config=c; study.systemMVA=net.sbase; study.baseHz=net.f0;
    study.genBus=net.busIDs(s.sys.genBus);
    study.genIndices=(1:s.sys.ng).';
    study.siteIndex=[]; study.auxIndex=[];
    study.siteMVA=s.siteMVA; study.originalLoad=s.originalMVA;
    study.kind=repmat({'SM'},1,s.sys.ng);
    study.inertia=(s.sys.H.*s.sys.mbase).';
    [pl,ql]=psnet.staticLoads(net);
    replacements=[];
    if isfield(c,'ibr') && ~isempty(c.ibr)
        replacements=[c.ibr.bus];
        assert(numel(unique(replacements))==numel(replacements) && ...
            all(ismember(replacements,study.genBus)),'Check converter bus IDs.');
    end
    for k=1:s.sys.ng
        bus=study.genBus(k); name=sprintf('generator_%d',bus);
        j=find(replacements==bus,1);
        if isempty(j)
            d=devices.synchronousMachine(name,bus,s.x0(k,:).',s.sys,k);
        else
            entry=c.ibr(j); study.kind{k}=upper(entry.kind); study.inertia(k)=0;
            switch study.kind{k}
                case 'GFL', def=devices.gfl();
                case 'GFM', def=devices.gfm();
                otherwise, error('case39:IBR','Expected GFL or GFM.');
            end
            b=s.sys.genBus(k);
            Sg=s.S0(b)+complex(pl(b),ql(b));
            base=struct('f0',net.f0,'sbase',net.sbase);
            d=def.fromOperatingPoint(name,bus,s.V0(b),Sg,entry.p,base);
        end
        model.devices{end+1}=d;
    end
    % Stamp each original load as its own terminal component. The designated
    % record is replaced once; other IDs on the same bus remain connected.
    for k=1:numel(net.loads)
        row=net.loads(k); bus=net.busIDs(row.i);
        if s.enabled && bus==c.site.bus && strcmp(row.id,c.site.id), continue; end
        y=complex(row.pl,-row.ql)/(net.sbase*abs(s.V0(row.i))^2);
        model.devices{end+1}=devices.admittance(sprintf('load_%d_%s',bus,row.id),bus,y);
    end
    if s.enabled
        bus=c.site.bus;
        study.auxIndex=numel(model.devices)+1;
        model.devices{end+1}=devices.admittance('site_auxiliary',bus,s.auxY);
        study.siteIndex=numel(model.devices)+1;
        model.devices{end+1}=devices.dataCenter('site_computing',bus,s.xdc,s.data, ...
            s.siteMVA,net.sbase,c.work,c.site.relay,c.site.modeSchedule);
    end
    model.events=struct('time',{},'name',{},'apply',{});
    switch c.event
        case 'fault'
            row=find(net.busIDs==c.faultBus);
            if numel(row)~=1 || ~isfinite(c.faultOhms) || c.faultOhms==0 || c.off<=c.on
                error('case39:Fault','Check fault bus, nonzero impedance, and clearing time.');
            end
            y=(net.buses(row).basekv^2/net.sbase)/c.faultOhms;
            model.events=addEvent(model.events,c.on,'fault on', ...
                @(t,m,x) stampFault(t,m,x,row,y),c.stop);
            model.events=addEvent(model.events,c.off,'fault cleared', ...
                @(t,m,x) stampFault(t,m,x,row,-y),c.stop);
            % Optional line protection opens the faulted circuit at clearing.
            % Remove both series and charging admittances from the RAW model.
            if isfield(c,'openLine') && ~isempty(c.openLine)
                [known,ends]=ismember(c.openLine,net.busIDs);
                assert(numel(ends)==2 && all(known) && ends(1)~=ends(2), ...
                    'Specify two distinct valid line-end bus numbers.');
                from=[net.branches.i]; to=[net.branches.j];
                pick=(from==ends(1) & to==ends(2)) | (from==ends(2) & to==ends(1));
                assert(nnz(pick)==1,'Expected a unique in-service line.');
                stamp=sparse(psnet.admittance(numel(net.busIDs),net.branches(pick),[]));
                label=sprintf('open line %d-%d',c.openLine);
                model.events=addEvent(model.events,c.off,label, ...
                    @(t,m,x) openCircuit(t,m,x,stamp),c.stop);
            end
        case 'trip'
            k=find(study.genBus==c.tripBus);
            if numel(k)~=1, error('case39:Trip','Trip bus must identify one generator.'); end
            model.events=addEvent(model.events,c.on,'generator trip', ...
                @(t,m,x) tripMachine(t,m,x,study.genIndices(k)),c.stop);
        case 'none'
            % No network event.
        otherwise
            error('case39:Event','Unknown disturbance %s.',c.event);
    end
    if s.enabled
        % Explicit breakpoints keep the adaptive solver from stepping over
        % forcing discontinuities; voltage and device states remain coupled.
        w=c.work;
        points=[w.rampAt; w.rampAt+w.rampTime; c.site.relay.enable];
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
            model.events=addEvent(model.events,points(k),'input breakpoint',@breakpoint,c.stop);
        end
    end
    [~,order]=sort([model.events.time]);
    model.events=model.events(order);
end

function events=addEvent(events,t,label,callback,stop)
    if ~isfinite(t) || t<0, error('case39:Event','Event time must be finite and nonnegative.'); end
    if t<=stop
        events(end+1)=struct('time',t,'name',label,'apply',callback);
    end
end

function [m,x]=stampFault(~,m,x,k,admittance)
    m.Y(k,k)=m.Y(k,k)+admittance;
end

function [m,x]=openCircuit(~,m,x,stamp)
    m.Y=m.Y-stamp;
end

function [m,x]=tripMachine(~,m,x,k)
    m.devices{k}.context.online=false;
end

function [m,x]=breakpoint(~,m,x)
    % The continuous forcing changes here; kick the solver onto its new segment.
end
