function out = simulateReference(cfg)
% out=case39legacy.simulateReference('matched') or edit c=case39legacy.config('emt'); out=case39legacy.simulateReference(c).
    if nargin==0, cfg='matched'; end
    if ~isstruct(cfg), cfg=case39legacy.config(cfg); end
    validateattributes(cfg.dt,{'numeric'},{'scalar','finite','positive'});
    validateattributes(cfg.stop,{'numeric'},{'scalar','finite','nonnegative'});
    validateattributes(cfg.stride,{'numeric'},{'scalar','integer','positive'});
    if ~any(strcmp(cfg.event,{'fault','trip','none'})), error('case39:Event','Unknown event.'); end
    if ~strcmp(cfg.event,'none') && (~isfinite(cfg.on) || cfg.on<0)
        error('case39:Event','Invalid event time.');
    end
    if strcmp(cfg.event,'fault') && (cfg.off<=cfg.on || abs(cfg.faultOhms)==0)
        error('case39:Event','Supply a nonzero fault impedance and clearing time after insertion.');
    end
    if ~strcmp(cfg.name,'baseline')
        w=cfg.work;
        if w.rampTime<=0 || w.frequency<=0 || w.duty<=0 || w.duty>=1 || w.start<0 || ...
                w.amplitude<0 || w.base-2*w.amplitude*w.duty<0
            error('case39:Workload','Invalid workload parameters.');
        end
        sc=cfg.site.modeSchedule;
        if ~isempty(sc) && (size(sc,2)~=2 || any(diff(sc(:,1))<=0) || ...
                any(sc(:,1)<0) || any(~ismember(sc(:,2),0:2)))
            error('case39:Schedule','Use ordered [time,0|1|2] rows.');
        end
    end
    s=case39legacy.initialize(cfg); sys=s.sys; net=s.net;
    on=true(sys.ng,1); x=s.x0; z=s.xdc; m=s.computingModel.mode(); ts=case39legacy.timeGrid(cfg,s.enabled);
    fb=find(net.busIDs==cfg.faultBus,1); trip=find(net.busIDs(sys.genBus)==cfg.tripBus,1);
    if strcmp(cfg.event,'fault') && isempty(fb), error('case39:Bus','Fault bus missing.'); end
    if strcmp(cfg.event,'trip') && isempty(trip), error('case39:Bus','Trip generator missing.'); end
    faultZ=0;
    if ~isempty(fb), faultZ=cfg.faultOhms/(net.buses(fb).basekv^2/net.sbase); end
    activeFault=false; [fac,h]=case39legacy.switchNetwork(s,on,0,0);
    a0=case39legacy.stage(0,x,z,m,cfg.work.start,s,on,fac,h);
    out.initial=struct('V',s.V0,'rawV',s.rawV,'voltageResidual',max(abs(a0.V-s.V0)), ...
        'machineRate',max(abs(a0.dx(:))),'dcRate',max([0;abs(a0.dz)]), ...
        'siteMVA',s.siteMVA,'originalMVA',s.originalMVA,'replacedMW',s.replacedMW);
    n=numel(ts); reserve=min(n,ceil(n/cfg.stride)+100);
    out.t=zeros(reserve,1); out.V=zeros(reserve,numel(s.V0));
    out.Eterm=zeros(reserve,sys.ng); out.f=out.Eterm; out.Pgen=out.f; out.Qgen=out.f;
    out.eventLog=cell(0,2); out.config=cfg; out.busIDs=net.busIDs;
    out.genBus=net.busIDs(sys.genBus); out.maxPortResidual=0;
    if s.enabled
        out.site=struct('states',zeros(reserve,9),'volts',zeros(reserve,4), ...
            'P',zeros(reserve,1),'Q',zeros(reserve,1),'itMW',zeros(reserve,1), ...
            'chipMW',zeros(reserve,1),'work',zeros(reserve,1),'mode',zeros(reserve,1));
    end
    r=0;
    for j=1:n
        t=ts(j); changed=false;
        if strcmp(cfg.event,'trip') && on(trip) && t>=cfg.on-1e-9
            on(trip)=false; [fac,h]=case39legacy.switchNetwork(s,on,0,0);
            out.eventLog(end+1,:)={t,'generator trip'}; changed=true;
        elseif strcmp(cfg.event,'fault')
            desired=t>=cfg.on-1e-9 && t<cfg.off-1e-9;
            if activeFault~=desired
                activeFault=desired; [fac,h]=case39legacy.switchNetwork(s,on,fb*desired,faultZ);
                if desired, tag='fault on'; else, tag='fault cleared'; end
                out.eventLog(end+1,:)={t,tag}; changed=true;
            end
        end
        u=cfg.work.start;
        if s.enabled, u=s.computingModel.workload(t+1e-11,cfg.work); end
        a=case39legacy.stage(t,x,z,m,u,s,on,fac,h);
        if s.enabled
            old=m.name;
            [m,z]=s.computingModel.supervisor(t,abs(a.V(s.k)),z,s.data,m,cfg.site.relay,cfg.site.modeSchedule);
            if ~strcmp(old,m.name)
                a=case39legacy.stage(t,x,z,m,u,s,on,fac,h); changed=true;
                out.eventLog(end+1,:)={t,m.name};
            end
        end
        out.maxPortResidual=max(out.maxPortResidual,a.res);
        if mod(j-1,cfg.stride)==0 || (s.enabled && (changed || j==n))
            r=r+1; out.t(r)=t; out.V(r,:)=a.V.'; out.f(r,:)=net.f0*(1+x(:,2)).';
            eterm=abs(a.V(sys.genBus)); eterm(~on)=0; out.Eterm(r,:)=eterm.';
            out.Pgen(r,:)=a.pg.'; out.Qgen(r,:)=a.qg.';
            if s.enabled
                aux=conj(s.auxY)*abs(a.V(s.k))^2*net.sbase;
                out.site.itMW(r)=s.siteMVA*a.dc.pGrid;
                out.site.P(r)=out.site.itMW(r)+real(aux); out.site.Q(r)=imag(aux);
                out.site.work(r)=u; out.site.chipMW(r)=s.siteMVA*a.dc.pChip;
                out.site.states(r,:)=z.'; out.site.volts(r,:)=a.dc.volts.';
                codes={'online','backup','bypass','recovery'};
                out.site.mode(r)=find(strcmp(m.name,codes))-1;
            end
        end
        if j==n, break; end
        dt=ts(j+1)-t;
        if ~s.enabled, dt=cfg.dt; end
        xp=s.machineModel.limit(x+dt*a.dx,a.V,sys,on); zp=z+dt*a.dz;
        up=u;
        if s.enabled, up=s.computingModel.workload(ts(j+1)-min(dt/4,1e-10),cfg.work); end
        b=case39legacy.stage(ts(j+1),xp,zp,m,up,s,on,fac,h);
        x=s.machineModel.limit(x+0.5*dt*(a.dx+b.dx),b.V,sys,on);
        z=z+0.5*dt*(a.dz+b.dz);
        out.maxPortResidual=max(out.maxPortResidual,b.res);
        if any(~isfinite(x(:))) || (s.enabled && (any(~isfinite(z)) || any(z(1:4)<=0)))
            error('case39:State','Invalid state at t=%.8g s; check operating point and reduce dt.',ts(j+1));
        end
    end
    names={'t','V','Eterm','f','Pgen','Qgen'};
    for k=1:numel(names)
        v=out.(names{k}); out.(names{k})=v(1:r,:);
    end
    if s.enabled
        names=fieldnames(out.site);
        for k=1:numel(names)
            v=out.site.(names{k}); out.site.(names{k})=v(1:r,:);
        end
    end
    out.lastGeneratorState=x; out.lastSiteState=z;
end
