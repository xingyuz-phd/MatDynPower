function r=channels(r,s)
% Add physical-unit example channels to the general simulation result.
    r.config=s.config; r.genBus=s.genBus;
    n=numel(r.t); ng=numel(s.genIndices);
    r.Eterm=zeros(n,ng); r.f=r.Eterm; r.Pgen=r.Eterm; r.Qgen=r.Eterm;
    r.kind=s.kind; r.inertia=s.inertia; r.angle=zeros(n,ng); r.baseHz=s.baseHz;
    r.iRef=nan(n,ng); r.iLim=r.iRef; r.iCv=r.iRef; r.aw=r.iRef;
    for k=1:ng
        d=r.devices{s.genIndices(k)};
        v=r.V(:,r.busIDs==s.genBus(k));
        power=s.systemMVA*v.*conj(d.current(:,1));  % positive into network
        r.Pgen(:,k)=real(power); r.Qgen(:,k)=imag(power);
        r.Eterm(:,k)=abs(v).*cellfun(@(ctx) double(ctx.online),d.context(:));
        r.angle(:,k)=d.x(:,1);
        if strcmp(s.kind{k},'SM')
            r.f(:,k)=s.baseHz*(1+d.x(:,2));
        else
            r.f(:,k)=s.baseHz*d.x(:,2);
            if strcmp(s.kind{k},'GFL'), def=devices.gfl(); else, def=devices.gfm(); end
            for j=1:n
                [~,~,diag]=def.dae(r.t(j),d.x(j,:).',v(j),d.context{j});
                r.iRef(j,k)=abs(diag.iref); r.iLim(j,k)=abs(diag.ilim);
                r.iCv(j,k)=abs(diag.icv); r.aw(j,k)=abs(diag.aw);
            end
        end
    end
    if isempty(s.siteIndex), return; end
    computingModel=devices.dataCenter();
    it=r.devices{s.siteIndex}; aux=r.devices{s.auxIndex};
    if isfield(it.context{end},'vrtLog'), r.site.vrtLog=it.context{end}.vrtLog; end
    v=r.V(:,r.busIDs==s.config.site.bus);
    powerIT=-s.systemMVA*v.*conj(it.current(:,1));
    power=powerIT-s.systemMVA*v.*conj(aux.current(:,1));
    r.site.P=real(power); r.site.Q=imag(power); r.site.itMW=real(powerIT);
    r.site.states=it.x(:,1:9); r.site.volts=zeros(n,4);
    r.site.mode=zeros(n,1); r.site.chipMW=zeros(n,1); r.site.work=zeros(n,1);
    r.site.iBat=zeros(n,1); r.site.returnTimer=zeros(n,1);
    names={'online','backup','bypass','recovery'};
    for j=1:n
        ctx=it.context{j}; t=r.t(j);
        u=computingModel.workload(t+1e-11,s.config.work);
        [~,a]=computingModel.stateRates(t,it.x(j,1:9).',ctx.p,abs(v(j)),u,ctx.mode);
        r.site.mode(j)=find(strcmp(ctx.mode.name,names))-1;
        r.site.iBat(j)=a.iBat;
        if r.site.mode(j)==1 && isfinite(ctx.mode.normalSince)
            r.site.returnTimer(j)=max(0,t-ctx.mode.normalSince);
        end
        r.site.chipMW(j)=s.siteMVA*a.pChip;
        r.site.volts(j,:)=a.volts.'; r.site.work(j)=u;
    end
    if isfield(it,'vrtTrace') && ~isempty(it.vrtTrace)
        % Control ticks can be much denser than the requested output grid.
        % Columns: time, raw |V|, meter RMS, age, lower, upper, request,
        % continuous qualifying dwell immediately before a mode change.
        z=it.vrtTrace;
        r.site.vrtTrace=z;
        step=s.config.site.relay.detector.step;
        tt=r.t(:);
        k=floor((tt-z(1,1)+16*eps(max(1,abs(tt))))/step)+1;
        k=max(1,min(k,size(z,1)));
        r.site.vrtVoltage=z(k,3);
        r.site.vrtTau=z(k,4);
        r.site.vrtLow=z(k,5);
        r.site.vrtHigh=z(k,6);
        r.site.vrtRequest=logical(z(k,7));
        r.site.returnTimer=z(k,8).*(r.site.mode==1);
    end
end
