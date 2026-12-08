function a = stage(t,x,z,m,u,s,on,fac,h)
% Every derivative evaluation sees the terminal voltage for that same stage.
    [a.V,ed,eq]=case39legacy.norton(x,fac,s.sys,on,numel(s.V0));
    a.dz=[]; a.dc=[]; a.res=0;
    if s.enabled
        % The grid-facing current and bypass conductance depend on x and mode
        % only. Its voltage-dependent power is evaluated after the KCL solve.
        [~,port]=s.computingModel.stateRates(t,z,s.data,1,u,m);
        scale=s.siteMVA/s.net.sbase;
        port.activeCurrent=scale*port.activeCurrent;
        port.conductance=scale*port.conductance;
        [a.V,~,a.res]=case39legacy.siteVoltage(a.V,h,s.k,port);
        [a.dz,a.dc]=s.computingModel.stateRates(t,z,s.data,abs(a.V(s.k)),u,m);
    end
    [a.dx,a.pg,a.qg]=s.machineModel.derivatives(x,a.V,ed,eq,s.sys,on);
end
