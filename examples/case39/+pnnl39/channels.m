function r=channels(r,s)
% Add physical-unit example channels to the general simulation result.
    r.config=s.config; r.genBus=s.genBus;
    n=numel(r.t); ng=numel(s.genIndices);
    r.Eterm=zeros(n,ng); r.f=r.Eterm; r.Pgen=r.Eterm; r.Qgen=r.Eterm;
    for k=1:ng
        d=r.devices{s.genIndices(k)};
        v=r.V(:,r.busIDs==s.genBus(k));
        power=s.systemMVA*v.*conj(d.current(:,1));  % positive into network
        r.Pgen(:,k)=real(power); r.Qgen(:,k)=imag(power);
        r.Eterm(:,k)=abs(v).*cellfun(@(ctx) double(ctx.online),d.context(:));
        r.f(:,k)=s.baseHz*(1+d.x(:,2));
    end
    if isempty(s.siteIndex), return; end
    computingModel=devices.dataCenter();
    it=r.devices{s.siteIndex}; aux=r.devices{s.auxIndex};
    v=r.V(:,r.busIDs==s.config.site.bus);
    powerIT=-s.systemMVA*v.*conj(it.current(:,1));
    power=powerIT-s.systemMVA*v.*conj(aux.current(:,1));
    r.site.P=real(power); r.site.Q=imag(power); r.site.itMW=real(powerIT);
    r.site.states=it.x(:,1:9); r.site.volts=zeros(n,4);
    r.site.mode=zeros(n,1); r.site.chipMW=zeros(n,1); r.site.work=zeros(n,1);
    names={'online','backup','bypass','recovery'};
    for j=1:n
        ctx=it.context{j}; t=r.t(j);
        u=computingModel.workload(t+1e-11,s.config.work);
        [~,a]=computingModel.stateRates(t,it.x(j,1:9).',ctx.p,abs(v(j)),u,ctx.mode);
        r.site.mode(j)=find(strcmp(ctx.mode.name,names))-1;
        r.site.chipMW(j)=s.siteMVA*a.pChip;
        r.site.volts(j,:)=a.volts.'; r.site.work(j)=u;
    end
end
