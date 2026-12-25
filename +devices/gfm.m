function d = gfm(name,bus,V0,S0,p,base)
%GFM Grid-forming converter on a balanced positive-sequence network.
%   def = devices.gfm(); p = def.parameters(base.f0);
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
% DSE_IBR, IBR_EMT_case39, Bus 38. The grid reactor includes the 0.001 pu
% interface on the converter base. The network retains its original GSU.
    if nargin==0, f0=60; end
    p.f0=f0; p.mbase=1000; p.Imax=1.2;
    p.cf=0.2; p.lf=0.08; p.rf=0.003; p.lg=0.201; p.rg=0.01;
    p.fbw_c=500; p.zt_c=0.707; p.fbw_v=100; p.zt_v=1;
    p.rv=0.003; p.lv=0.05; p.H=2; p.D=20; p.Kq=0.2; p.w_f=100;
    p.Qref=0.0360458; % Vref is solved to match the specified terminal power.
end

function [M,alg]=massMatrix(p)
    wb=2*pi*p.f0;
    m=[1/wb;2*p.H;p.cf/wb;p.cf/wb;1/p.w_f;ones(4,1); ...
        p.lf/wb;p.lf/wb;p.lg/wb;p.lg/wb];
    M=spdiags(m,0,13,13); alg=false(13,1);
end

function d=fromOperatingPoint(name,bus,V0,S0,p,base)
    validateattributes(V0,{'numeric'},{'scalar','finite','nonzero'});
    validateattributes(S0,{'numeric'},{'scalar','finite'});
    validateattributes(base.sbase,{'numeric'},{'real','scalar','finite','positive'});
    validateattributes([p.f0,p.mbase,p.Imax,p.cf,p.lf,p.lg,p.fbw_c,p.zt_c, ...
        p.fbw_v,p.zt_v,p.w_f,p.H,p.D],{'numeric'},{'real','finite','positive'});
    validateattributes([p.rf,p.rg,p.rv,p.lv,p.Kq],{'numeric'},{'real','finite','nonnegative'});
    validateattributes(p.Qref,{'numeric'},{'real','scalar','finite'});
    assert(p.f0==base.f0,'devices:GFMBase','Check converter and network frequencies.');
    wb=2*pi*p.f0;
    p.Kpc=2*p.zt_c*p.fbw_c/p.f0*p.lf-p.rf;
    p.Kic=(2*pi*p.fbw_c)^2*p.lf/wb;
    p.Kpv=2*p.zt_v*p.fbw_v/p.f0*p.cf;
    p.Kiv=(2*pi*p.fbw_v)^2*p.cf/wb;
    p.Kaw_v=1/p.Kpv;
    ratio=p.mbase/base.sbase;
    ig=conj(S0/V0)/ratio;
    vf=V0+complex(p.rg,p.lg)*ig;
    source=vf+complex(p.rv,p.lv)*ig;
    theta=angle(source); rot=exp(-1i*theta);
    ig=ig*rot; vf=vf*rot; ic=ig+1i*p.cf*vf;
    if abs(source)<=eps || abs(ic)>=p.Imax
        error('devices:GFMOperatingPoint','Check source voltage and current headroom at bus %g.',bus);
    end
    % At equilibrium the voltage PI supplies grid current. Its feedforward
    % provides the remaining capacitor current to the current controller.
    sf=vf*conj(ig); xi=ig/p.Kiv; gamma=(vf+p.rf*ic)/p.Kic;
    d.name=char(name); d.bus=bus;
    d.x0=[theta;1;real(vf);imag(vf);abs(source);real(xi);imag(xi); ...
        real(gamma);imag(gamma);real(ic);imag(ic);real(ig);imag(ig)];
    d.variableNames={'theta','omega','vfd','vfq','voc','xiD','xiQ', ...
        'gammaD','gammaQ','icd','icq','igd','igq'};
    [d.M,d.alg]=massMatrix(p);
    d.context=struct('type','GFM','online',true,'p',p,'ratio',ratio, ...
        'Pref',real(sf),'Qref',p.Qref,'Vref',abs(source)+p.Kq*(imag(sf)-p.Qref));
    d.evaluate=@equations;
    [f,i]=equations(0,d.x0,V0,d.context);
    assert(norm(f,inf)<1e-9 && abs(V0*conj(i)-S0)<1e-9, ...
        'devices:GFMInitialization','Inconsistent GFM equilibrium at bus %g.',bus);
end

function [f,i,a]=equations(~,x,v,c)
% DSE_IBR Manuscript/gfl-gfm-ode.tex, GFM panel.
    p=c.p; rot=exp(1i*x(1)); w=x(2);
    vf=complex(x(3),x(4)); ic=complex(x(10),x(11)); ig=complex(x(12),x(13));
    sf=vf*conj(ig);
    % P-f droop and its low-pass filter: kp=1/D, wz=D/(2H).
    freq=p.D*(1-w)+c.Pref-real(sf);
    volt=c.Vref-x(5)+p.Kq*(c.Qref-imag(sf));
    e=x(5)-complex(p.rv,w*p.lv)*ig-vf;
    ref=p.Kpv*e+p.Kiv*complex(x(6),x(7))+1i*w*p.cf*vf;
    mag=abs(ref); lim=ref;
    if mag>p.Imax, lim=ref*(p.Imax/mag); end
    delta=lim-ref; aw=p.Kaw_v*delta;
    ev=ic-ig-1i*w*p.cf*vf;
    ei=lim-ic;
    % Current controller cross-decoupling cancels the rotating-frame term.
    ec=p.Kpc*ei+p.Kic*complex(x(8),x(9))-vf-p.rf*ic;
    eg=vf-v(1)*conj(rot)-complex(p.rg,w*p.lg)*ig;
    f=[w-1;freq;real(ev);imag(ev);volt;real(e+aw);imag(e+aw); ...
        real(ei);imag(ei);real(ec);imag(ec);real(eg);imag(eg)];
    i=c.ratio*rot*ig;
    if ~c.online, f(:)=0; i=0; end
    if nargout>2
        a=struct('iref',ref,'ilim',lim,'icv',ic,'ig',ig,'deltaI',delta, ...
            'aw',aw,'limited',mag>p.Imax,'vf',vf,'sf',sf);
    end
end
