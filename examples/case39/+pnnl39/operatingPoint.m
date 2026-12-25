function s = operatingPoint(c)
% Solve the example's operating point for both descriptor and reference runs.
    computingModel = devices.dataCenter();
    machineModel = devices.synchronousMachine();
    s.computingModel = computingModel;
    s.machineModel = machineModel;
    [net,dyn] = psio.readCase(c.raw,c.dyr);
    % Optional constant-power-factor load perturbation, applied BEFORE PF.
    if isfield(c,'loadScale') && ~isempty(c.loadScale)
        edit=c.loadScale;
        validateattributes(edit.factor,{'numeric'},{'scalar','real','positive','finite'});
        row=find(net.busIDs==edit.bus); assert(isscalar(row),'Unknown perturbation bus.');
        j=find([net.loads.i]==row & strcmp({net.loads.id},edit.id));
        assert(isscalar(j),'Expected one demand record.');
        net.loads(j).pl=net.loads(j).pl*edit.factor;
        net.loads(j).ql=net.loads(j).ql*edit.factor;
    end
    nb = numel(net.busIDs);
    Y = psnet.admittance(nb,net.branches,net.xfmrs);
    [V0,S0] = psnet.powerFlow(net,Y);
    s.rawV = V0;
    s.Ynetwork = Y;
    s.enabled = ~strcmp(c.name,'baseline');
    s.k = find(net.busIDs==c.site.bus,1);
    s.data = computingModel.parameters(net.f0);
    if isfield(c.site,'recoveryRamp')
        validateattributes(c.site.recoveryRamp,{'numeric'},{'real','scalar','finite','positive'});
        s.data.ramp=c.site.recoveryRamp;
    end
    s.siteMVA=0; s.auxY=0; s.xdc=[];
    s.originalMVA=0; s.replacedMW=0;
    if s.enabled
        if isempty(s.k), error('case39:Site','Site bus is missing.'); end
        k=s.k; rows=find([net.loads.i]==k & strcmp({net.loads.id},c.site.id));
        if numel(rows)~=1, error('case39:Site','Expected exactly one matching in-service RAW load.'); end
        idx=rows(1); load0=net.loads(idx);
        s.originalMVA=complex(load0.pl,load0.ql);
        vr=abs(V0(k)); md=computingModel.mode(); p=s.data; u0=c.work.start;
        s.auxY=complex(c.site.staticMW,-c.site.staticMvar)/(net.sbase*vr^2);
        switch c.name
            case 'matched'
                [~,a]=computingModel.stateRates(0,computingModel.initial(p,vr,u0),p,vr,u0,md);
                s.siteMVA=(load0.pl-c.site.staticMW)/a.pGrid;
                if abs(c.site.staticMvar-load0.ql)>1e-8
                    error('case39:MatchedQ','Matched case requires the original reactive demand.');
                end
            case 'emt'
                [~,a]=computingModel.stateRates(0,computingModel.initial(p,vr,1),p,vr,1,md);
                s.siteMVA=(c.site.fullMW-c.site.staticMW)/a.pGrid;
            case 'nameplate'
                s.siteMVA=c.site.nameplateMVA;
        end
        if ~(s.siteMVA>0), error('case39:Base','Invalid positive site aggregation base.'); end
        % Outer iteration makes the PF demand agree with the solved RMS equilibrium.
        v=vr;
        for it=1:30
            z=computingModel.initial(p,v,u0); [~,a]=computingModel.stateRates(0,z,p,v,u0,md);
            aux=conj(s.auxY)*v^2*net.sbase;
            net.loads(idx).pl=s.siteMVA*a.pGrid+real(aux);
            net.loads(idx).ql=imag(aux);
            [V0,S0]=psnet.powerFlow(net,Y);
            vnew=abs(V0(k));
            deltaV=abs(vnew-v); v=vnew;
            if deltaV<2e-12, break; end
        end
        if deltaV>=2e-12, error('case39:SitePF','Site/PF initialization did not converge.'); end
        s.xdc=computingModel.initial(p,abs(V0(k)),u0);
        s.replacedMW=net.loads(idx).pl;
    end
    [pAll,qAll]=psnet.staticLoads(net);
    [s.x0,s.sys]=machineModel.initialize(net,dyn,V0,S0,pAll,qAll,2*pi*net.f0);
    pStatic=pAll; qStatic=qAll;
    if s.enabled
        % Only the selected record is removed; other IDs at this bus remain.
        pStatic(s.k)=pStatic(s.k)-net.loads(idx).pl/net.sbase;
        qStatic(s.k)=qStatic(s.k)-net.loads(idx).ql/net.sbase;
    end
    s.Ydyn=Y+diag((pStatic-1i*qStatic)./abs(V0).^2);
    if s.enabled, s.Ydyn(s.k,s.k)=s.Ydyn(s.k,s.k)+s.auxY; end
    s.net=net; s.V0=V0; s.S0=S0;
end
