function results=testIBRDevices(config)
%TESTIBRDEVICES Standalone tests on the Bus 35 and 38 RAW starting values.
% From the project root, run addpath('tests'); results=testIBRDevices();
% To exercise the locked outer-loop tuning, use testIBRDevices(mixedConfig39()).
% Defaults are tested with imposed terminal voltage. The tuned controls are
% tested through each RAW generator step-up transformer, with fixed HV side.
    base=struct('sbase',100,'f0',60);
    V=[1.04930*exp(1i*5.6231*pi/180),1.02650*exp(1i*7.8015*pi/180)];
    S=[6.5+2.12642i,8.3+0.22960i]; buses=[35,38];
    defs={devices.gfl(),devices.gfm()};
    for k=1:2
        def=defs{k}; p=def.parameters(base.f0); b=buses(k); duration=.06; Z=0;
        if nargin>0
            p=config.ibr([config.ibr.bus]==b).p;
            % RAW transformer impedances on 100 MVA. The HV-side tap is
            % included in the source as referred to the generator side.
            zGsu=[.0143i,.0008+.0156i]; Z=zGsu(k);
            % The tuned GFL power loop accumulates error more slowly.
            if k==1, duration=.24; end
        end
        d=def.fromOperatingPoint('converter',b,V(k),S(k),p,base);
        x=d.x0; c=d.context; v=V(k);
        [f,i,a]=d.evaluate(0,x,v,c);
        assert(isreal(x) && numel(d.variableNames)==numel(x));
        assert(all(diag(d.M)>0) && ~any(d.alg));
        assert(norm(d.M\f,inf)<1e-8 && abs(v*conj(i)-S(k))<1e-10);
        assert(~a.limited && abs(a.aw)<1e-12 && abs(a.iref-a.icv)<1e-10);
        assert(abs(a.ig*exp(1i*x(1))*p.mbase/base.sbase-i)<1e-10);
        % An identical rotation of all phasors changes no internal variable.
        rotated=def.fromOperatingPoint('rotated',b,v*exp(.25i),S(k),p,base);
        assert(norm(rotated.x0(2:end)-x(2:end),inf)<1e-10);
        assert(abs(exp(1i*(rotated.x0(1)-x(1)))-exp(.25i))<1e-10);
        % An excessive dispatch must be rejected, not silently clipped.
        bad=p; bad.Imax=.1; rejected=false;
        try
            def.fromOperatingPoint('overloaded',b,v,S(k),bad,base);
        catch err
            rejected=strcmp(err.identifier,['devices:' c.type 'OperatingPoint']);
        end
        assert(rejected);
        % Drive both axes of the unsaturated reference above Imax, check
        % vector direction, anti-windup signs and physical state continuity.
        y=x;
        if k==1
            y(7:8)=y(7:8)+[.2;-.16]; awRows=7:8; innerRows=9:10;
        else
            y(6:7)=y(6:7)+[2;1.6]/c.p.Kiv; awRows=6:7; innerRows=8:9;
        end
        [fr,ir,r]=d.evaluate(0,y,v,c);
        assert(r.limited && abs(abs(r.ilim)-p.Imax)<1e-12);
        assert(abs(r.ilim/r.iref-p.Imax/abs(r.iref))<1e-12);
        assert(abs(ir-i)<1e-12 && abs(r.icv-a.icv)<1e-12);
        if k==1
            target=complex(real(r.deltaI)/p.Kp_P,-imag(r.deltaI)/p.Kp_Q);
        else
            target=r.deltaI/c.p.Kpv;
        end
        assert(abs(target-r.aw)<1e-12);
        assert(norm(fr(awRows)-[real(target);imag(target)],inf)<1e-10);
        u=r.ilim-r.icv;
        assert(norm(fr(innerRows)-[real(u);imag(u)],inf)<1e-10);
        % Zero current reference is a well-defined point of the limiter.
        z=zeros(size(x)); q=c; q.Pref=0; q.Qref=0;
        [fz,~,rz]=d.evaluate(0,z,v,q);
        assert(all(isfinite(fz)) && rz.iref==0 && rz.ilim==0 && ~rz.limited);
        q=c; q.online=false;
        [fo,io]=d.evaluate(0,x,v,q);
        assert(all(fo==0) && io==0);
        % The source behind Z is reduced to 20% for a finite duration.
        % Resolve clearing exactly, with no reset of any converter state.
        m=full(diag(d.M));
        E=v-Z*i;
        drop=@(y) Z*c.ratio*complex(y(end-1),y(end))*exp(1i*y(1));
        opts=odeset('RelTol',2e-6,'AbsTol',1e-8,'MaxStep',.01);
        [~,sag]=ode15s(@(t,y) d.evaluate(t,y,.2*E+drop(y),c)./m,0:.0005:duration,x,opts);
        [~,post]=ode15s(@(t,y) d.evaluate(t,y,E+drop(y),c)./m,[0:.0005:.1,.105:.005:2],sag(end,:).',opts);
        ys=sag(end,:).'; yp=post(end,:).';
        [~,~,r0]=d.evaluate(duration,ys,.2*E+drop(ys),c);
        [~,~,r1]=d.evaluate(duration+2,yp,E+drop(yp),c);
        assert(r0.limited && abs(r0.aw)>0);
        assert(~r1.limited && abs(r1.aw)<1e-12);
        assert(norm(post(end,:).'-x,inf)<.02);
        results(k)=struct('type',c.type,'initialSlope',norm(d.M\f,inf), ...
            'powerError',abs(v*conj(i)-S(k)),'initialIcv',abs(a.icv), ...
            'Zsystem',Z,'sagDuration',duration,'sagIref',abs(r0.iref),'sagIlim',abs(r0.ilim), ...
            'recoveryStateError',norm(post(end,:).'-x,inf)); %#ok<AGROW>
    end
end
