function d = gfl(name,bus,V0,S0,p,base)
%GFL Grid-following converter on a balanced positive-sequence network.
%   def = devices.gfl(); p = def.parameters(base.f0);
%   d = def.fromOperatingPoint(name,bus,V0,S0,p,base);
% V0 and injected S0 are system pu. Device dq variables use p.mbase MVA.
% theta is measured from the common synchronous axis. omega is absolute pu.
% d.evaluate returns optional diagnostics as a third output.
    if nargin==0
        d=struct('parameters',@parameters,'fromOperatingPoint',@fromOperatingPoint, ...
            'massMatrix',@massMatrix,'dae',@equations);
        return
    end
    d=fromOperatingPoint(name,bus,V0,S0,p,base);
end

function p=parameters(f0)
% DSE_IBR, IBR_EMT_case39, Bus 35. The grid reactor includes the 0.001 pu
% interface on the converter base. The network retains its original GSU.
    if nargin==0, f0=60; end
    p.f0=f0; p.mbase=1000; p.Imax=1.2;
    p.cf=0.2; p.lf=0.08; p.rf=0.003; p.lg=0.021; p.rg=0.001;
    p.fbw_c=500; p.zt_c=0.707; p.fbw_pll=20; p.zt_pll=0.707;
    p.w_z=100; p.w_f=100; % power-filter rates in 1/s
    p.Kp_P=1; p.Ki_P=10; p.Kp_Q=1; p.Ki_Q=10;
end

function [M,alg]=massMatrix(p)
    wb=2*pi*p.f0;
    m=[1/wb;1/wb;p.cf/wb;p.cf/wb;1/p.w_z;1/p.w_f;ones(4,1); ...
        p.lf/wb;p.lf/wb;p.lg/wb;p.lg/wb];
    M=spdiags(m,0,14,14); alg=false(14,1);
end

function d=fromOperatingPoint(name,bus,V0,S0,p,base)
    validateattributes(V0,{'numeric'},{'scalar','finite','nonzero'});
    validateattributes(S0,{'numeric'},{'scalar','finite'});
    validateattributes(base.sbase,{'numeric'},{'real','scalar','finite','positive'});
    validateattributes([p.f0,p.mbase,p.Imax,p.cf,p.lf,p.lg,p.fbw_c,p.zt_c, ...
        p.fbw_pll,p.zt_pll,p.w_z,p.w_f,p.Kp_P,p.Ki_P,p.Kp_Q,p.Ki_Q], ...
        {'numeric'},{'real','finite','positive'});
    validateattributes([p.rf,p.rg],{'numeric'},{'real','finite','nonnegative'});
    assert(p.f0==base.f0,'devices:GFLBase','Check converter and network frequencies.');
    wb=2*pi*p.f0;
    p.Kpc=2*p.zt_c*p.fbw_c/p.f0*p.lf-p.rf;
    p.Kic=(2*pi*p.fbw_c)^2*p.lf/wb;
    p.KpPLL=2*p.zt_pll*p.fbw_pll/p.f0;
    p.KiPLL=(2*pi*p.fbw_pll)^2/wb;
    p.KiPLLoverWb=p.KiPLL/wb;
    p.Kaw_P=1/p.Kp_P; p.Kaw_Q=1/p.Kp_Q;
    ratio=p.mbase/base.sbase;
    ig=conj(S0/V0)/ratio;
    vf=V0+complex(p.rg,p.lg)*ig;
    theta=angle(vf); ig=ig*exp(-1i*theta); vf=abs(vf);
    ic=ig+1i*p.cf*vf;
    if vf<=eps || abs(ic)>=p.Imax
        error('devices:GFLOperatingPoint','Check filter voltage and current headroom at bus %g.',bus);
    end
    % Filter-side measured power includes the grid reactor losses.
    sf=vf*conj(ig); gamma=(vf+p.rf*ic)/p.Kic;
    d.name=char(name); d.bus=bus;
    d.x0=[theta;1;vf;0;real(sf);imag(sf);real(ic)/p.Ki_P;-imag(ic)/p.Ki_Q; ...
        real(gamma);imag(gamma);real(ic);imag(ic);real(ig);imag(ig)];
    d.variableNames={'theta','omega','vfd','vfq','pm','qm','sigmaP','sigmaQ', ...
        'gammaD','gammaQ','icd','icq','igd','igq'};
    [d.M,d.alg]=massMatrix(p);
    d.context=struct('type','GFL','online',true,'p',p,'ratio',ratio, ...
        'Pref',real(sf),'Qref',imag(sf));
    d.evaluate=@equations;
    [f,i]=equations(0,d.x0,V0,d.context);
    assert(norm(f,inf)<1e-9 && abs(V0*conj(i)-S0)<1e-9, ...
        'devices:GFLInitialization','Inconsistent GFL equilibrium at bus %g.',bus);
end

function [f,i,a]=equations(~,x,v,c)
% DSE_IBR Manuscript/gfl-gfm-ode.tex, GFL panel. The d-axis follows Vf.
    p=c.p; rot=exp(1i*x(1)); w=x(2);
    vf=complex(x(3),x(4)); ic=complex(x(11),x(12)); ig=complex(x(13),x(14));
    sf=vf*conj(ig);
    ep=c.Pref-x(5); eq=c.Qref-x(6);
    ref=complex(p.Kp_P*ep+p.Ki_P*x(7),-p.Kp_Q*eq-p.Ki_Q*x(8));
    mag=abs(ref); lim=ref;
    if mag>p.Imax, lim=ref*(p.Imax/mag); end
    delta=lim-ref;
    % The Q integrator has a negative sign in the q-axis current command.
    aw=complex(p.Kaw_P*real(delta),-p.Kaw_Q*imag(delta));
    ev=ic-ig-1i*w*p.cf*vf;
    pll=p.KpPLL*imag(ev)/p.cf+p.KiPLLoverWb*x(4);
    ei=lim-ic;
    % Current controller cross-decoupling cancels the rotating-frame term.
    ec=p.Kpc*ei+p.Kic*complex(x(9),x(10))-vf-p.rf*ic;
    eg=vf-v(1)*conj(rot)-complex(p.rg,w*p.lg)*ig;
    f=[w-1;pll;real(ev);imag(ev);real(sf)-x(5);imag(sf)-x(6); ...
        ep+real(aw);eq+imag(aw);real(ei);imag(ei);real(ec);imag(ec);real(eg);imag(eg)];
    i=c.ratio*rot*ig;
    if ~c.online, f(:)=0; i=0; end
    if nargout>2
        a=struct('iref',ref,'ilim',lim,'icv',ic,'ig',ig,'deltaI',delta, ...
            'aw',aw,'limited',mag>p.Imax,'vf',vf,'sf',sf);
    end
end
