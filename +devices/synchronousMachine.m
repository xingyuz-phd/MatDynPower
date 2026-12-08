function d = synchronousMachine(name,bus,x0,sys,k)
%SYNCHRONOUSMACHINE GENROU, IEEET1 and a HYGOV or TGOV1 governor.
%   sg = devices.synchronousMachine();
%   d = sg.fromOperatingPoint(name,bus,Vt,Sg,unit,base) builds a device at
%   its specified complex terminal voltage and injected power (system pu).
%   d = devices.synchronousMachine(name,bus,x0,sys,k) accepts the 14 states
%   and parameter record returned by sg.initialize for an imported network.
%   The last two DAE variables are stator id and iq on machine base.
    if nargin==0
        d=struct('fromOperatingPoint',@fromOperatingPoint,'initialize',@initialize, ...
            'massMatrix',@buildMassMatrix,'dae',@equations, ...
            'derivatives',@derivatives,'limit',@limit);
        return
    end
    if nargin<5, k=1; end
    validateattributes(k,{'numeric'},{'scalar','integer','>=',1,'<=',sys.ng});
    if ~isvector(x0), x0=x0(k,:); end
    validateattributes(x0,{'numeric'},{'real','finite','numel',14});
    p=machineParameters(sys,k);
    d=assembleDevice(name,bus,x0(:),p);
end

function d=assembleDevice(name,bus,x0,p)
    % Isolated fault diagnostic; the default mask is the original implementation.
    p.hydroAudit = zeros(1,6);
    % Stator constraints in rotor coordinates at the winding equilibrium.
    id0=(x0(3)-x0(5))/(p.Xd_p-p.Xl);
    iq0=(-x0(4)-x0(6))/(p.Xq_p-p.Xl);
    d.name=char(name); d.bus=bus; d.x0=[x0;id0;iq0];
    d.variableNames={'delta','dw','Eqp','Edp','psikd','psikq','Vm','VR', ...
        'Efd','xF','xGov1','xGov2','xGov3','xGov4','id','iq'};
    [d.M,d.alg,p.rowScale]=buildMassMatrix(p);
    d.context=struct('parameters',p,'online',true);
    d.evaluate=@equations;
end

function p=machineParameters(sys,k)
    p=sys;
    fields=fieldnames(sys);
    for n=1:numel(fields)
        field=fields{n}; value=sys.(field);
        if numel(value)==sys.ng, p.(field)=value(k); end
    end
    p.ng=1; p.genBus=1;
end

function [M,alg,w]=buildMassMatrix(p,k)
% Accept a device parameter struct or the fleet parameter struct plus index.
    if nargin>1, p=machineParameters(p,k); end
    alg=false(16,1);
    alg(7)=p.TR<=1e-6;
    alg(13:14)=~p.isHygov;       % reserved slots in the two-state TGOV1
    alg(15:16)=true;
    % Undo the derivative normalization of the shared device kernels. The
    % swing row is in torque pu; winding and control rows use their native
    % time constants. Algebraic rows retain the stator/measurement residual.
    w=ones(16,1);
    w(2:9)=[2*p.H;p.Tdo_p;p.Tqo_p;p.Tdo_pp;p.Tqo_pp;p.TR;p.TA;p.TE];
    if p.TF>1e-6, w(10)=p.TF; end
    if p.isHygov
        gp=p.hygov{1}; w(11:14)=[gp(4);gp(2)*gp(3);gp(5);gp(9)];
    else
        gp=p.tgov1{1}; w(11:12)=[gp(2);gp(6)];
    end
    w(alg)=1;
    M=spdiags(w.*double(~alg),0,16,16);
end

function d=fromOperatingPoint(name,bus,Vt,Sg,unit,base)
% Vt is a complex positive-sequence phasor and Sg=P+jQ is the power
% injected by this unit on base.sbase MVA. Supply PSS/E parameter vectors
% unit.genrou, unit.ieeet1 and exactly one of unit.hygov or unit.tgov1.
% unit.mbase is in MVA and base.f0 is in Hz.
    validateattributes(Vt,{'numeric'},{'scalar','finite','nonzero'});
    validateattributes(Sg,{'numeric'},{'scalar','finite'});
    validateattributes(base.sbase,{'numeric'},{'real','scalar','finite','positive'});
    validateattributes(base.f0,{'numeric'},{'real','scalar','finite','positive'});
    validateattributes(unit.mbase,{'numeric'},{'real','scalar','finite','positive'});
    hasHydro=isfield(unit,'hygov') && ~isempty(unit.hygov);
    hasSteam=isfield(unit,'tgov1') && ~isempty(unit.tgov1);
    if hasHydro==hasSteam
        error('devices:Governor','Supply one HYGOV or TGOV1 coefficient vector.');
    end
    dyn.genrou=unit.genrou(:).'; dyn.ieeet1=unit.ieeet1(:).';
    dyn.isHygov=hasHydro; dyn.hygov={[]}; dyn.tgov1={[]};
    if hasHydro
        validateattributes(unit.hygov,{'numeric'},{'real','finite','vector','numel',12});
        dyn.hygov={unit.hygov(:).'};
    else
        validateattributes(unit.tgov1,{'numeric'},{'real','finite','vector','numel',7});
        dyn.tgov1={unit.tgov1(:).'};
    end
    validateattributes(dyn.genrou,{'numeric'},{'real','finite','vector','numel',14});
    validateattributes(dyn.ieeet1,{'numeric'},{'real','finite','vector','numel',14});
    p=parameterData(dyn,1,unit.mbase,base.sbase,2*pi*base.f0);
    [row,p.Vref,p.Pref]=equilibriumState(Vt,Sg,p,1);
    d=assembleDevice(name,bus,row.',p);
    [residual,port]=d.evaluate(0,d.x0,Vt,d.context);
    if any(~isfinite([residual;port])) || norm(residual,inf)>1e-8 || ...
            abs(Vt*conj(port)-Sg)>1e-8*max(1,abs(Sg))
        error('devices:MachineEquilibrium', ...
            'The supplied terminal conditions do not yield a feasible machine equilibrium.');
    end
end

function [x0,sys]=initialize(net,dyn,V0,S0,pLoad,qLoad,w0)
% Initialize the generating units of an imported network from solved bus data.
    genBus=[net.gens.i].';
    sys=parameterData(dyn,genBus,[net.gens.mbase].',net.sbase,w0);
    x0=zeros(sys.ng,14);
    for k=1:sys.ng
        b=genBus(k);
        Sg=S0(b)+(pLoad(b)+1i*qLoad(b));
        [x0(k,:),sys.Vref(k),sys.Pref(k)]=equilibriumState(V0(b),Sg,sys,k);
    end
end

function sys=parameterData(dyn,genBus,mbase,sbase,w0)
    ng=numel(genBus);
    sys.ng     = ng;
    sys.w0     = w0;
    sys.sbase  = sbase;
    sys.genBus = genBus;
    sys.mbase  = mbase;

    % Unpack GENROU parameters
    G = dyn.genrou;
    sys.Tdo_p  = G(:, 1);  sys.Tdo_pp = G(:, 2);
    sys.Tqo_p  = G(:, 3);  sys.Tqo_pp = G(:, 4);
    sys.H      = G(:, 5);  sys.D      = G(:, 6);
    sys.Xd     = G(:, 7);  sys.Xq     = G(:, 8);
    sys.Xd_p   = G(:, 9);  sys.Xq_p   = G(:, 10);
    sys.Xd_pp  = G(:, 11); sys.Xl     = G(:, 12);

    % Derived subtransient coefficients
    sys.Kd1   = (sys.Xd_pp - sys.Xl) ./ (sys.Xd_p - sys.Xl);
    sys.Kd2   = (sys.Xd_p - sys.Xd_pp) ./ (sys.Xd_p - sys.Xl);
    sys.Kq1   = (sys.Xd_pp - sys.Xl) ./ (sys.Xq_p - sys.Xl);
    sys.Kq2   = (sys.Xq_p - sys.Xd_pp) ./ (sys.Xq_p - sys.Xl);
    sys.Gd_fb = (sys.Xd_p - sys.Xd_pp) ./ ((sys.Xd_p - sys.Xl).^2);
    sys.Gq_fb = (sys.Xq_p - sys.Xd_pp) ./ ((sys.Xq_p - sys.Xl).^2);

    % Generator Norton admittance on system base
    sys.Yg_sys = 1.0 ./ (1j * sys.Xd_pp .* (sbase ./ sys.mbase));

    % Unpack IEEET1 parameters
    E = dyn.ieeet1;
    sys.TR    = E(:, 1);  sys.KA    = E(:, 2);  sys.TA = E(:, 3);
    sys.VRMAX = E(:, 4);  sys.VRMIN = E(:, 5);
    sys.KE    = E(:, 6);  sys.TE    = E(:, 7);
    sys.KF    = E(:, 8);  sys.TF    = E(:, 9);
    sys.SatA  = zeros(ng, 1);
    sys.SatB  = zeros(ng, 1);

    sys.isHygov = dyn.isHygov;
    sys.hygov   = dyn.hygov;
    sys.tgov1   = dyn.tgov1;
    sys.Vref    = zeros(ng, 1);
    sys.Pref    = zeros(ng, 1);
    for k=1:ng
        [sys.SatA(k),sys.SatB(k)]=saturationFit(E(k,11),E(k,12),E(k,13),E(k,14));
    end
end

function [row,vref,pref]=equilibriumState(Vt,Sg_sys,sys,k)
% Solve M*xdot=f with xdot=0, using terminal power and voltage.
% Stator relations determine the rotor angle and winding fluxes. Exciter
% and governor balances then identify their setpoints and initial states.
    Sg_m   = Sg_sys * (sys.sbase / sys.mbase(k));
    It_m   = conj(Sg_m / Vt);

    % Rotor angle & d-q projection (Vd + j*Vq = j*Vt*exp(-j*delta))
    Eq_bar = Vt + 1j * sys.Xq(k) * It_m;
    delta0 = angle(Eq_bar);
    Vdq    = 1j * Vt   * exp(-1j * delta0);
    Idq    = 1j * It_m * exp(-1j * delta0);
    Vd = real(Vdq); Vq = imag(Vdq);
    Id = real(Idq); Iq = imag(Idq);

    % GENROU states
    Eqp0   = Vq + sys.Xd_p(k) * Id;
    Edp0   = (sys.Xq(k) - sys.Xq_p(k)) * Iq;
    psikd0 = Eqp0 - (sys.Xd_p(k) - sys.Xl(k)) * Id;
    psikq0 = -Edp0 - (sys.Xq_p(k) - sys.Xl(k)) * Iq;
    Efd0   = Eqp0 + (sys.Xd(k) - sys.Xd_p(k)) * Id;

    % IEEET1 states
    VM0 = abs(Vt);
    SE0 = saturation(Efd0, sys.SatA(k), sys.SatB(k));
    VR0 = (sys.KE(k) + SE0) * Efd0;
    vref = VM0 + VR0 / sys.KA(k);
    xF0 = Efd0;

    % Governor states
    Pm0 = Vd * Id + Vq * Iq; % Ra = 0
    if sys.isHygov(k)
        gp = sys.hygov{k};
        R = gp(1); At = gp(10); qNL = gp(12);
        q0 = Pm0 / At + qNL;
        g0 = q0;
        c0 = g0;
        pref = R * c0;
        gInit = [0.0, c0, g0, q0];
    else
        gp = sys.tgov1{k};
        R = gp(1);
        pref = R * Pm0;
        gInit = [Pm0, Pm0, 0.0, 0.0];
    end

    row = [delta0, 0.0, Eqp0, Edp0, psikd0, psikq0, ...
                VM0, VR0, Efd0, xF0, gInit];
end

function [f,current] = equations(~,x,v,ctx)
    p=ctx.parameters; f=zeros(16,1);
    if ~ctx.online
        current=0;
        if p.TR<=1e-6, f(7)=-x(7); end
        if ~p.isHygov, f(13:14)=-x(13:14); end
        f(15:16)=-x(15:16);
        return
    end
    rotor=exp(1i*x(1)); vdq=1i*v(1)*conj(rotor);
    eq=p.Kd1*x(3)+p.Kd2*x(5);
    ed=p.Kq1*x(4)-p.Kq2*x(6);
    id=x(15); iq=x(16);
    f(15)=eq-imag(vdq)-p.Xd_pp*id;
    f(16)=real(vdq)-ed-p.Xd_pp*iq;
    current=(iq-1i*id)*rotor*(p.mbase/p.sbase);
    row=x(1:14).';
    if p.isHygov
        [g,pm]=hygov(row,1,x(2),p);
        governor=p.hygov{1};
        valve=x(12)+x(11)/governor(2);
        valveRate=g(2)+g(1)/governor(2);
        if ~p.hydroAudit(2) && ((valve>=governor(7) && valveRate>0) || (valve<=governor(8) && valveRate<0))
            g(2)=-g(1)/governor(2);
        end
    else
        [g,pm]=tgov1(row,1,x(2),p);
        g(3:4)=-row(13:14);
    end
    f(11:14)=g.';
    f(1:6)=genrou(row,1,p,id,iq,eq,ed,pm).';
    f(7:10)=ieeet1(row,1,p,v(1)).';
    if p.TR<=1e-6, f(7)=abs(v(1))-x(7); end
    f=p.rowScale.*f;
end

function rates = genrou(x,k,sys,Id,Iq,EqSub,EdSub,Pm)
    dw=x(k,2); Eqp=x(k,3); Edp=x(k,4); psikd=x(k,5); psikq=x(k,6); Efd=x(k,9);
    % --- GENROU ---
    Te = EqSub * Iq + EdSub * Id;
    Tm = Pm / (1.0 + dw);
    if isfield(sys,'hydroAudit') && ((sys.hydroAudit(5) && sys.isHygov(k)) || sys.hydroAudit(6))
        Tm = Pm;
    end

    ddelta = sys.w0 * dw;
    ddw    = (Tm - Te - sys.D(k) * dw) / (2.0 * sys.H(k));

    dpsikd = (Eqp - psikd - (sys.Xd_p(k) - sys.Xl(k)) * Id) / sys.Tdo_pp(k);
    XadIfd = Eqp + (sys.Xd(k) - sys.Xd_p(k)) * ...
        (Id - sys.Gd_fb(k) * (psikd + (sys.Xd_p(k) - sys.Xl(k)) * Id - Eqp));
    dEqp   = (Efd - XadIfd) / sys.Tdo_p(k);

    dpsikq = (-Edp - psikq - (sys.Xq_p(k) - sys.Xl(k)) * Iq) / sys.Tqo_pp(k);
    dEdp   = (-Edp + (sys.Xq(k) - sys.Xq_p(k)) * ...
        (Iq - sys.Gq_fb(k) * (psikq + (sys.Xq_p(k) - sys.Xl(k)) * Iq + Edp))) / sys.Tqo_p(k);

    rates = [ddelta, ddw, dEqp, dEdp, dpsikd, dpsikq];
end

function rates = ieeet1(x,k,sys,Vt)
    VM=x(k,7); VR=x(k,8); Efd=x(k,9); xF=x(k,10);
    % --- IEEET1 ---
    Vt_mag = abs(Vt);
    if sys.TR(k) > 1e-6
        dVM     = (Vt_mag - VM) / sys.TR(k);
        VM_used = VM;
    else
        dVM     = 0.0;
        VM_used = Vt_mag;
    end
    if sys.TF(k) > 1e-6
        VF  = (sys.KF(k) / sys.TF(k)) * (Efd - xF);
        dxF = (Efd - xF) / sys.TF(k);
    else
        VF  = 0.0;
        dxF = 0.0;
    end
    dVR = (sys.KA(k) * (sys.Vref(k) - VM_used - VF) - VR) / sys.TA(k);
    if (VR >= sys.VRMAX(k) && dVR > 0) || (VR <= sys.VRMIN(k) && dVR < 0)
        dVR = 0.0;
    end
    SE   = saturation(Efd, sys.SatA(k), sys.SatB(k));
    dEfd = (VR - (sys.KE(k) + SE) * Efd) / sys.TE(k);

    rates = [dVM, dVR, dEfd, dxF];
end

function [rates, Pm] = hygov(x,k,dw,sys)
    ef = x(k, 11); xc = x(k, 12); gpos = x(k, 13); q = x(k, 14);
    gp = sys.hygov{k};
    R = gp(1); r = gp(2); Tr = gp(3); Tf = gp(4); Tg = gp(5);
    VELM = gp(6); GMAX = gp(7); GMIN = gp(8);
    Tw = gp(9); At = gp(10); Dturb = gp(11); qNL = gp(12);

    flags = zeros(1,6);
    if isfield(sys,'hydroAudit'), flags=sys.hydroAudit; end
    ratio = sys.mbase(k) / sys.sbase;
    c = xc + ef/r;
    if ~flags(2), c = min(max(c, GMIN), GMAX); end
    def_dt = (sys.Pref(k) - dw - R*c - ef)/Tf;
    dxc_dt = ef/(r*Tr);
    if flags(1), dxc_dt = ef/ratio; end
    dg_dt = (c - gpos)/Tg;
    if flags(2)
        dxc_dt = min(max(dxc_dt, -VELM-ef/r), VELM-ef/r);
        if (xc >= GMAX && dxc_dt > 0) || (xc <= GMIN && dxc_dt < 0)
            dxc_dt = 0;
        end
    else
        if (c >= GMAX && dxc_dt > 0) || (c <= GMIN && dxc_dt < 0)
            dxc_dt = 0;
        end
        dg_dt = min(max(dg_dt,-VELM),VELM);
        if (gpos >= GMAX && dg_dt > 0) || (gpos <= GMIN && dg_dt < 0)
            dg_dt = 0;
        end
    end
    h = (q / max(gpos,1e-4))^2;
    dq_dt = (1-h)/Tw;
    if flags(3), dq_dt = dq_dt/ratio; end
    if flags(4), Dturb = Dturb*ratio; end
    Pm = At*h*(q-qNL) - Dturb*gpos*dw;
    rates = [def_dt, dxc_dt, dg_dt, dq_dt];
end

function [rates, Pm] = tgov1(x,k,dw,sys)
    x1 = x(k, 11); x2 = x(k, 12);
    gp = sys.tgov1{k};
    R = gp(1); T1 = gp(2); VMAX = gp(3); VMIN = gp(4);
    T2 = gp(5); T3 = gp(6); Dt = gp(7);

    dx1_dt = ((sys.Pref(k) - dw) / R - x1) / T1;
    if (x1 >= VMAX && dx1_dt > 0) || (x1 <= VMIN && dx1_dt < 0)
        dx1_dt = 0.0;
    end
    dx2_dt = (x1 - x2) / T3;
    Pm     = x2 + (T2 / T3) * (x1 - x2) - Dt * dw;
    rates = [dx1_dt, dx2_dt, 0, 0];
end

function [A, B] = saturationFit(E1, SE1, E2, SE2)
    if SE2 <= 0
        A = 1e9; B = 0.0;
        return;
    end
    if SE1 <= 0
        A = E1;
    else
        k = sqrt((E1 * SE1) / (E2 * SE2));
        A = (E1 - k * E2) / (1.0 - k);
    end
    B = (E2 * SE2) / ((E2 - A)^2);
end

function se = saturation(E, A, B)
    if E > A
        se = B * ((E - A)^2) / E;
    else
        se = 0.0;
    end
end

function [dx, Pe_mw, Qe_mvar] = derivatives(x, V, Epp_d, Epp_q, sys, genOn)
    dx      = zeros(size(x));
    Pe_mw   = zeros(sys.ng, 1);
    Qe_mvar = zeros(sys.ng, 1);

    for k = 1:sys.ng
        if ~genOn(k), continue; end

        delta = x(k, 1);  dw    = x(k, 2);

        Vt  = V(sys.genBus(k));
        Vdq = 1j * Vt * exp(-1j * delta);
        Vd  = real(Vdq);
        Vq  = imag(Vdq);

        % Machine-base stator currents (Ra = 0, X''d = X''q)
        Id = (Epp_q(k) - Vq) / sys.Xd_pp(k);
        Iq = (Vd - Epp_d(k)) / sys.Xd_pp(k);

        Pe_m = Vd * Id + Vq * Iq;
        Qe_m = Vq * Id - Vd * Iq;
        Pe_mw(k)   = Pe_m * sys.mbase(k);
        Qe_mvar(k) = Qe_m * sys.mbase(k);

        if sys.isHygov(k)
            [dx(k,11:14), Pm] = hygov(x,k,dw,sys);
        else
            [dx(k,11:14), Pm] = tgov1(x,k,dw,sys);
        end
        dx(k,1:6) = genrou(x,k,sys,Id,Iq,Epp_q(k),Epp_d(k),Pm);
        dx(k,7:10) = ieeet1(x,k,sys,Vt);
    end
end

function x = limit(x, V, sys, genOn)
    for k = 1:sys.ng
        if ~genOn(k), continue; end
        if sys.TR(k) <= 1e-6
            x(k, 7) = abs(V(sys.genBus(k)));
        end
        x(k, 8) = min(max(x(k, 8), sys.VRMIN(k)), sys.VRMAX(k));
        if sys.isHygov(k)
            gp = sys.hygov{k};
            r = gp(2); GMAX = gp(7); GMIN = gp(8);
            x(k, 13) = min(max(x(k, 13), GMIN), GMAX);
            c = x(k, 12) + x(k, 11) / r;
            if c > GMAX
                x(k, 12) = GMAX - x(k, 11) / r;
            elseif c < GMIN
                x(k, 12) = GMIN - x(k, 11) / r;
            end
        else
            gp = sys.tgov1{k};
            VMAX = gp(3); VMIN = gp(4);
            x(k, 11) = min(max(x(k, 11), VMIN), VMAX);
        end
    end
end
