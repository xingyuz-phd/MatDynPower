function d = dataCenter(name,bus,x0,p,siteMVA,systemMVA,work,relay,modeSchedule)
%DATACENTER Balanced UPS/PSU computing branch with an RMS current port.
% Local descriptor variables 1:9 are the four energies and five PI states.
% Variables 10:11 are the grid-aligned AFE current and the bypass conductance
% on the device base. Their algebraic equations close the terminal current
% and energy balances simultaneously with network KCL.
    if nargin<8, relay=[]; end
    if nargin<9, modeSchedule=[]; end
    validateattributes(siteMVA,{'numeric'},{'scalar','real','finite','positive'});
    validateattributes(systemMVA,{'numeric'},{'scalar','real','finite','positive'});
    assert(numel(x0)==9 && all(isfinite(x0(:))),'Supply the nine RMS equilibrium states.');
    if ~isempty(modeSchedule) && (size(modeSchedule,2)~=2 || any(~isfinite(modeSchedule(:))) || ...
            any(diff(modeSchedule(:,1))<=0) || any(~ismember(modeSchedule(:,2),0:2)))
        error('devices:ModeSchedule','Use increasing [time,code] rows with mode code 0, 1, or 2.');
    end
    m=dc.mode(); x0=x0(:);
    [~,initial]=dc.evaluate(0,x0,p,1,work.start,m);
    d.name=char(name); d.bus=bus;
    d.x0=[x0;initial.activeCurrent;initial.conductance];
    d.variableNames={'Eafe','Evsi','Epfc','Ebuck','xiAFE','xiBat','xiVSI', ...
        'xiPFC','xiBuck','iAFE','gBypass'};
    d.alg=[false(9,1);true(2,1)];
    % With E in per unit on Sbase/omegaBase, (1/omegaBase)*E' is power pu.
    d.M=spdiags([ones(4,1)/p.wb;ones(5,1);0;0],0,11,11);
    d.context=struct('p',p,'siteMVA',siteMVA,'systemMVA',systemMVA, ...
        'work',work,'relay',relay,'schedule',modeSchedule,'mode',m, ...
        'relayEnabled',false,'requested',false);
    d.evaluate=@equations;
    d.guards=@guards;
    d.transition=@transition;
    d.settle=@settle;
end

function [f,current] = equations(t,x,v,c)
    vm=abs(v(1));
    u=dc.workload(t,c.work);
    [rate,a]=dc.evaluate(t,x(1:9),c.p,vm,u,c.mode,x(10:11));
    f=[rate(1:4)/c.p.wb;rate(5:9);a.activeCurrent-x(10);a.conductance-x(11)];
    % The aligned-current angle is undefined at a zero phasor; a linear
    % continuation in the last 1e-8 pu keeps network trial states finite.
    current=-(c.siteMVA/c.systemMVA)*(x(10)*v(1)/max(vm,1e-8)+x(11)*v(1));
end

function [g,direction] = guards(t,~,v,c)
    % Every active guard crosses upward. A 1e-8 pu deadband prevents a
    % just-detected voltage crossing from retriggering on solver restart.
    g=-ones(6,1); direction=ones(6,1); tolV=1e-8;
    m=c.mode; r=c.relay; vm=abs(v(1));
    if ~isempty(c.schedule)
        k=m.lastSchedule+1;
        if k<=size(c.schedule,1), g(5)=t-c.schedule(k,1); end
    elseif ~isempty(r)
        bandMargin=min(vm-r.band(1),r.band(2)-vm);
        if isnan(m.abnormalSince)
            g(1)=-bandMargin-tolV; tau=0;
        else
            g(1)=bandMargin-tolV; tau=max(t-m.abnormalSince,0);
        end
        if ~c.relayEnabled
            g(3)=t-r.enable;
        else
            lo=envelope(r.low,min(tau,1.0));
            hi=envelope(r.high,min(tau,1.5));
            margin=min(vm-lo,hi-vm);
            if c.requested, g(2)=margin-tolV; else, g(2)=-margin-tolV; end
            if c.requested && ~strcmp(m.name,'backup')
                g(4)=t-(m.requestSince+r.delay);
            elseif ~c.requested && strcmp(m.name,'backup')
                g(4)=t-(m.normalSince+r.reconnect);
            end
        end
    end
    if strcmp(m.name,'recovery')
        g(6)=t-m.time+min(m.ibat0,0)/c.p.ramp;
    end
end

function [x,c,changed] = settle(t,x,v,c)
    % Detect level changes across an instantaneous network or device event.
    [g,~]=guards(t,x,v,c);
    priority=[3,1,2,5,4,6];
    k=find(g(priority)>=-4*eps(max(1,abs(t))),1);
    changed=~isempty(k);
    if changed, [x,c]=transition(priority(k),t,x,v,c); end
end

function [x,c] = transition(k,t,x,v,c)
    switch k
        case 1
            if isnan(c.mode.abnormalSince)
                c.mode.abnormalSince=t;
            else
                c.mode.abnormalSince=NaN;
            end
        case 2
            c.requested=~c.requested;
            if c.requested
                c.mode.requestSince=t; c.mode.normalSince=NaN;
            else
                c.mode.requestSince=NaN; c.mode.normalSince=t;
            end
        case 3
            c.relayEnabled=true;
        case 4
            if c.requested, next='backup'; else, next='online'; end
            [x,c]=switchMode(t,x,v,c,next);
        case 5
            n=c.mode.lastSchedule+1;
            names={'online','backup','bypass'};
            next=names{1+c.schedule(n,2)};
            c.mode.lastSchedule=n;
            [x,c]=switchMode(t,x,v,c,next);
        case 6
            [x,c]=switchMode(t,x,v,c,'online');
    end
end

function [x,c] = switchMode(t,x,v,c,target)
    old=c.mode.name;
    if strcmp(target,'online') && strcmp(old,'backup'), target='recovery'; end
    if strcmp(old,target), return; end
    if strcmp(target,'recovery')
        [~,a]=dc.evaluate(t,x(1:9),c.p,abs(v(1)),0,c.mode);
        c.mode.ibat0=a.iBat;
        x(5)=0;
    end
    if strcmp(old,'backup'), x(6)=0; end
    if strcmp(target,'backup'), x(5)=0; end
    if strcmp(old,'bypass') || strcmp(target,'bypass'), x(7)=0; end
    c.mode.name=target; c.mode.time=t;
end

function y = envelope(table,t)
    k=find(table(:,1)<=t,1,'last');
    if isempty(k), y=table(1,2); return; end
    if k==size(table,1), y=table(end,2); return; end
    w=(t-table(k,1))/(table(k+1,1)-table(k,1));
    y=table(k,2)+w*(table(k+1,2)-table(k,2));
end
