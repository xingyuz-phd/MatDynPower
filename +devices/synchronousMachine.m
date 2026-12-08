function d = synchronousMachine(name,bus,x0,sys,k)
%SYNCHRONOUSMACHINE GENROU, IEEET1 and HYGOV/TGOV1 as a one-port DAE.
% x0 is the 14-state vector at the operating point or an array (one row per
% generator) from sgen.initialize. Stator id and iq are algebraic unknowns on
% machine base. Port current is positive into the network, on system base.
    if nargin<5, k=1; end
    if ~isvector(x0), x0=x0(k,:); end
    x0=x0(:);
    assert(numel(x0)==14 && k>=1 && k<=sys.ng,'Invalid synchronous machine initial state or index.');
    p=sys;
    fields=fieldnames(sys);
    for n=1:numel(fields)
        field=fields{n}; value=sys.(field);
        if numel(value)==sys.ng, p.(field)=value(k); end
    end
    p.ng=1; p.genBus=1;
    id0=(x0(3)-x0(5))/(p.Xd_p-p.Xl);
    iq0=(-x0(4)-x0(6))/(p.Xq_p-p.Xl);
    d.name=char(name); d.bus=bus; d.x0=[x0;id0;iq0];
    d.variableNames={'delta','dw','Eqp','Edp','psikd','psikq','Vm','VR', ...
        'Efd','xF','xGov1','xGov2','xGov3','xGov4','id','iq'};
    d.alg=false(16,1);
    d.alg(7)=p.TR<=1e-6;
    d.alg(13:14)=~p.isHygov;       % reserved slots in the two-state TGOV1
    d.alg(15:16)=true;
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
    w(d.alg)=1;
    p.rowScale=w;
    d.M=spdiags(w.*double(~d.alg),0,16,16);
    d.context=struct('parameters',p,'online',true);
    d.evaluate=@equations;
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
        [g,pm]=sgen.hygov(row,1,x(2),p);
        governor=p.hygov{1};
        valve=x(12)+x(11)/governor(2);
        valveRate=g(2)+g(1)/governor(2);
        if (valve>=governor(7) && valveRate>0) || (valve<=governor(8) && valveRate<0)
            g(2)=-g(1)/governor(2);
        end
    else
        [g,pm]=sgen.tgov1(row,1,x(2),p);
        g(3:4)=-row(13:14);
    end
    f(11:14)=g.';
    f(1:6)=sgen.genrou(row,1,p,id,iq,eq,ed,pm).';
    f(7:10)=sgen.ieeet1(row,1,p,v(1)).';
    if p.TR<=1e-6, f(7)=abs(v(1))-x(7); end
    f=p.rowScale.*f;
end
