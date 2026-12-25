function s = operatingPoint(c)
% Match the computing load and its auxiliaries to the selected RAW demand.
    computingModel = devices.dataCenter();
    machineModel = devices.synchronousMachine();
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
    V0 = psnet.powerFlow(net,Y);
    s.Ynetwork = Y;
    k = find(net.busIDs==c.site.bus,1);
    s.data = computingModel.parameters(net.f0);
    if isfield(c.site,'recoveryRamp')
        validateattributes(c.site.recoveryRamp,{'numeric'},{'real','scalar','finite','positive'});
        s.data.ramp=c.site.recoveryRamp;
    end
    if isempty(k), error('case39:Site','Site bus is missing.'); end
    idx=find([net.loads.i]==k & strcmp({net.loads.id},c.site.id));
    if numel(idx)~=1, error('case39:Site','Expected exactly one matching in-service RAW load.'); end
    load0=net.loads(idx);
    s.originalMVA=complex(load0.pl,load0.ql);
    v=abs(V0(k)); md=computingModel.mode(); p=s.data; u0=c.work.start;
    s.auxY=complex(c.site.staticMW,-c.site.staticMvar)/(net.sbase*v^2);
    [~,a]=computingModel.stateRates(0,computingModel.initial(p,v,u0),p,v,u0,md);
    s.siteMVA=(load0.pl-c.site.staticMW)/a.pGrid;
    if abs(c.site.staticMvar-load0.ql)>1e-8
        error('case39:MatchedQ','Auxiliary load must supply the RAW reactive demand.');
    end
    if ~(s.siteMVA>0), error('case39:Base','Invalid positive site aggregation base.'); end
    % Match the power-flow demand to the solved RMS equilibrium.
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
    [pAll,qAll]=psnet.staticLoads(net);
    [s.x0,s.sys]=machineModel.initialize(net,dyn,V0,S0,pAll,qAll,2*pi*net.f0);
    s.net=net; s.V0=V0; s.S0=S0;
end
