function d = dataCenter(name,bus,x0,p,siteMVA,systemMVA,work,relay,modeSchedule)
%DATACENTER Balanced UPS/PSU computing-load descriptor model.
% model = devices.dataCenter() supplies the operating-point, parameter and
% equation functions. model.fromOperatingPoint(name,bus,V0,p,siteMVA, ...
% systemMVA,work) constructs a device at the online equilibrium.
% The explicit-state constructor accepts the nine physical states from a
% known operating point. The port variables are on the computing-load base.
    if nargin==0
        d.parameters=@parameters;
        d.initial=@initialStates;
        d.fromOperatingPoint=@fromOperatingPoint;
        d.massMatrix=@buildMassMatrix;
        d.dae=@equations;
        d.stateRates=@stateRates;
        d.workload=@workload;
        d.mode=@initialMode;
        d.supervisor=@sampledSupervisor;
        d.envelopeAt=@envelopeAt;
        return
    end
    if nargin<8, relay=[]; end
    if nargin<9, modeSchedule=[]; end
    validateattributes(siteMVA,{'numeric'},{'scalar','real','finite','positive'});
    validateattributes(systemMVA,{'numeric'},{'scalar','real','finite','positive'});
    assert(numel(x0)==9 && all(isfinite(x0(:))),'Supply the nine RMS equilibrium states.');
    if ~isempty(modeSchedule) && (size(modeSchedule,2)~=2 || any(~isfinite(modeSchedule(:))) || ...
            any(diff(modeSchedule(:,1))<=0) || any(~ismember(modeSchedule(:,2),0:2)))
        error('devices:ModeSchedule','Use increasing [time,code] rows with mode code 0, 1, or 2.');
    end
    if ~isempty(relay) && isempty(modeSchedule), validateRelay(relay); end
    m=initialMode(); x0=x0(:);
    % Port PI commands depend on the physical states, independent of terminal voltage.
    [~,initial]=powerBalances(0,x0,p,1,work.start,m);
    d.name=char(name); d.bus=bus;
    d.x0=[x0;initial.activeCurrent;initial.conductance];
    d.variableNames={'Eafe','Evsi','Epfc','Ebuck','xiAFE','xiBat','xiVSI', ...
        'xiPFC','xiBuck','iAFE','gBypass'};
    [d.M,d.alg]=buildMassMatrix(p);
    d.context=struct('p',p,'siteMVA',siteMVA,'systemMVA',systemMVA, ...
        'work',work,'relay',relay,'schedule',modeSchedule,'mode',m, ...
        'relayEnabled',false,'requested',false);
    % Metadata is changed only in accepted transitions. The final context
    % includes exact event times even for excursions between output samples.
    d.context.vrtLog=struct('time',{},'event',{},'voltage',{},'mode',{});
    d.evaluate=@equations;
    d.guards=@guards;
    d.transition=@transition;
    d.settle=@settle;
end

function d = fromOperatingPoint(name,bus,V0,p,siteMVA,systemMVA,work,relay,modeSchedule)
% Start the online UPS at the solved positive-sequence terminal phasor.
% Enforce the steady DAE with the same t=0 workload used during simulation.
    if nargin<8, relay=[]; end
    if nargin<9, modeSchedule=[]; end
    validateattributes(V0,{'numeric'},{'scalar','finite','nonzero'});
    u=workload(0,work);
    x0=initialStates(p,abs(V0),u);
    d=devices.dataCenter(name,bus,x0,p,siteMVA,systemMVA,work,relay,modeSchedule);
    f=equations(0,d.x0,V0,d.context);
    if any(~isfinite(f)) || norm(f,inf)>1e-9*(1+abs(u))
        error('devices:DataCenterInitial','Online operating point does not satisfy the device DAE.');
    end
end

function x = initialStates(p,v,u)
% Online equilibrium at the solved terminal voltage and local PSU workload.
    validateattributes(v,{'numeric'},{'real','finite','scalar','positive'});
    validateattributes(u,{'numeric'},{'real','finite','scalar','nonnegative'});
    % At the regulated voltages, the buck and PFC energy balances yield G.
    % Inverter losses fix its DC demand, and the AFE balance fixes iAFE.
    % Select the low-current root in both quadratic equations.
    chip = p.alpha*u;
    d = 1 - 12*p.Rpfc*chip;
    if d < 0, error('dc:PFC','Requested workload exceeds the PFC equilibrium limit.'); end
    G = 6*chip/(1 + sqrt(d));
    pInput = G + p.Rvsi*(G^2 + p.C(2)^2);
    d = v^2 - 4*p.Rafe*pInput;
    if d < 0, error('dc:AFE','No online equilibrium at the requested terminal voltage.'); end
    iAFE = 2*pInput/(v + sqrt(d));
    x = [p.C/2; [iAFE;0;G;G;chip]./p.ki];
end

function [M,isAlgebraic] = buildMassMatrix(p)
% The per-unit energy base is Sbase/omegaBase, so E'/omegaBase is power.
% Four energy balances, five PI integrals, then two algebraic port equations.
    isAlgebraic=[false(9,1);true(2,1)];
    M=spdiags([ones(4,1)/p.wb;ones(5,1);0;0],0,11,11);
end

function [f,current] = equations(t,x,v,c)
% Local rows of M*xdot=f. Current is positive into the network on system base.
    vm=abs(v(1));
    u=workload(t,c.work);
    [rhs,a]=powerBalances(t,x(1:9),c.p,vm,u,c.mode,x(10:11));
    f=[rhs;a.activeCurrent-x(10);a.conductance-x(11)];
    % The aligned-current angle is undefined at a zero phasor; a linear
    % continuation in the last 1e-8 pu keeps network trial states finite.
    current=-(c.siteMVA/c.systemMVA)*(x(10)*v(1)/max(vm,1e-8)+x(11)*v(1));
end

function [rhs,a] = powerBalances(t,x,p,v,u,m,algebraicPort)
% Reduced balanced three-phase RMS model from DC_RMS_Normal / DC_RMS_Bypass.
% Four energies, followed by AFE, battery, VSI, PFC and buck PI integrals.
    volts = sqrt(max(2*x(1:4)./p.C,1e-8));
    e = 1-volts([1;1;2;3;4]);
    cmd = p.kp.*e + p.ki.*x(5:9);
    sr = ~strcmp(m.name,'backup');
    si = ~strcmp(m.name,'bypass');
    bp = ~si;
    mb = ~sr;
    switch m.name
        case 'backup'
            ib = -cmd(2);
        case 'recovery'
            ib = min(0,m.ibat0+p.ramp*(t-m.time));
        case {'online','bypass'}
            ib = 0;
        otherwise
            error('dc:Mode','Unknown operating mode %s.',m.name);
    end
    ia = sr*cmd(1);
    id = si*cmd(3);
    iq = si*p.C(2)*volts(2);
    G = cmd(4);
    iL = cmd(5);
    % Standalone evaluations eliminate the two port equations. A descriptor
    % solve supplies their unknowns and uses the same power-balance equations.
    iaCommand = ia;
    bypassCommand = bp*G;
    bypassG = bypassCommand;
    if nargin>=7
        ia = algebraicPort(1);
        bypassG = algebraicPort(2);
    end
    pPsu = si*volts(2)^2*G + v^2*bypassG;         % all three phases
    pEq = pPsu/3*(1-p.Rpfc*G);                    % one PFC phase
    pVsiAC = volts(2)*id;
    pVsiDC = pVsiAC + p.Rvsi*(id^2+iq^2);
    pAFE = v*ia-p.Rafe*ia^2;
    pBat = p.vBat*ib;
    pBuckIn = volts(4)*iL;
    pChip = volts(4)^2*p.alpha*u;
    rhs = [pAFE-pVsiDC-pBat; pVsiAC-si*pPsu; pEq-pBuckIn; pBuckIn-pChip;
          [sr;mb;si;1;1].*e];
    a.activeCurrent = iaCommand;  % aligned with terminal voltage, site-base pu
    a.conductance = bypassCommand;  % extra bypass admittance, site-base pu
    a.pGrid = v*ia+v^2*bypassG;
    a.iBat = ib;
    a.volts = volts;
    a.pChip = 3*pChip;
    a.pBattery = pBat;
end

function [dx,a] = stateRates(t,x,p,v,u,m,varargin)
% Rate form of the same nine dynamic equations for standalone studies.
    [dx,a]=powerBalances(t,x,p,v,u,m,varargin{:});
    dx(1:4)=p.wb*dx(1:4);
end

function p = parameters(f0)
% Paper's balanced single-UPS aggregate, with PSU states on a per-phase base.
    p.wb = 2*pi*f0;
    p.paperMVA = 30*1.5;
    p.alpha = 10*0.05/1.5;
    p.C = [10; 1; 10*p.alpha; 2.5*p.alpha]; % AFE, VSI, PFC, buck
    p.Rafe = 0.003;
    p.Rvsi = 0.003;
    p.Rpfc = 0.003/p.alpha;
    p.vBat = 1;
    p.ramp = 0.5; % recovery of discharge current, pu/s
    w = 2*pi*[20;20;100;10;20]; % AFE, battery, VSI, PFC, buck controllers
    zeta = [0.707;1;1;1;1];
    c = p.C([1;1;2;3;4]);
    p.kp = 2*zeta.*w.*c/p.wb;
    p.ki = w.^2.*c/p.wb;
end

function u = workload(t,w)
% Local PSU power command. Duty is the high-level fraction; mean stays at base.
    ramp = min(max((t-w.rampAt)/w.rampTime,0),1);
    u = w.start+(w.base-w.start)*ramp;
    tau = t-w.waveAt;
    if tau>=0.001
        low = cos(2*pi*w.frequency*tau)>cos(pi*(1-w.duty));
        u = u+2*w.amplitude*((1-w.duty)-double(low));
    end
end

function m = initialMode()
% Relay memory is updated only at accepted network time levels.
    m = struct('name','online','time',0,'ibat0',0,'abnormalSince',NaN, ...
        'requestSince',NaN,'normalSince',NaN,'lastSchedule',0);
end

function validateRelay(r)
    if isfield(r,'returnGate') && ~isempty(r.returnGate) && ~isa(r.returnGate,'function_handle')
        error('devices:VRT','returnGate must be a function handle or empty.');
    end
    if isfield(r,'envelopeMaxTime')
        validateattributes(r.envelopeMaxTime,{'numeric'},{'real','vector','numel',2,'nonnegative'});
    end
    if isfield(r,'reconnectBand') && ~isempty(r.reconnectBand)
        validateattributes(r.reconnectBand,{'numeric'},{'real','vector','numel',2,'nonnegative','finite','increasing'});
    end
    for table={r.low,r.high}
        a=table{1};
        validateattributes(a,{'numeric'},{'real','2d','ncols',2,'nonempty','finite','nonnegative'});
        if any(diff(a(:,1))<=0)
            error('devices:VRT','VRT breakpoints must increase in time.');
        end
    end
    validateattributes(r.delay,{'numeric'},{'real','finite','scalar','nonnegative'});
    validateattributes(r.reconnect,{'numeric'},{'real','finite','scalar','nonnegative'});
end

function [low,high] = envelopeAt(r,tau)
% Evaluate the moving limits at scalar elapsed abnormal voltage time tau.
% Preserve the reference lookup caps for configurations without overrides.
    caps=[1 1.5];
    if isfield(r,'envelopeMaxTime'), caps=r.envelopeMaxTime; end
    low=envelope(r.low,min(tau,caps(1)));
    high=envelope(r.high,min(tau,caps(2)));
end

function value = returnMargin(r,v,t,x)
% Positive inside the optional reconnection band. No band means that
% clearing the envelope request alone qualifies for the return timer.
% A custom margin replaces the voltage gate only. The integrator can
% evaluate it on rejected steps. Never store or advance a timer here.
    if isfield(r,'returnGate') && ~isempty(r.returnGate)
        value=r.returnGate(t,v,x(1:9));
        validateattributes(value,{'numeric'},{'real','scalar','finite'});
        return
    end
    value=1;
    if isfield(r,'reconnectBand') && ~isempty(r.reconnectBand)
        value=min(v-r.reconnectBand(1),r.reconnectBand(2)-v);
    end
end

function [g,direction] = guards(t,x,v,c)
    % Every active guard crosses upward. A 1e-8 pu deadband prevents a
    % just-detected voltage crossing from retriggering on solver restart.
    g=-ones(7,1); direction=ones(7,1); tolV=1e-8;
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
            [lo,hi]=envelopeAt(r,tau);
            margin=min(vm-lo,hi-vm);
            if c.requested, g(2)=margin-tolV; else, g(2)=-margin-tolV; end
            if c.requested && ~strcmp(m.name,'backup')
                g(4)=t-(m.requestSince+r.delay);
            elseif ~c.requested && strcmp(m.name,'backup')
                ret=returnMargin(r,vm,t,x);
                if isnan(m.normalSince)
                    g(7)=ret; % enter the closed return band
                else
                    g(7)=-ret-tolV; % reset the dwell after an excursion
                    g(4)=t-(m.normalSince+r.reconnect);
                end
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
    priority=[3,1,2,7,5,4,6];
    k=find(g(priority)>=-4*eps(max(1,abs(t))),1);
    changed=~isempty(k);
    if changed, [x,c]=transition(priority(k),t,x,v,c); end
end

function [x,c] = transition(k,t,x,v,c)
    vm=abs(v(1));
    switch k
        case 1
            if isnan(c.mode.abnormalSince)
                c.mode.abnormalSince=t;
                c=logEvent(c,t,vm,'abnormal start');
            else
                c.mode.abnormalSince=NaN;
                c=logEvent(c,t,vm,'abnormal end');
            end
        case 2
            c.requested=~c.requested;
            if c.requested
                c=logEvent(c,t,vm,'request start');
                if strcmp(c.mode.name,'backup') && ~isnan(c.mode.normalSince)
                    c=logEvent(c,t,vm,'return reset');
                end
                c.mode.requestSince=t; c.mode.normalSince=NaN;
            else
                c.mode.requestSince=NaN;
                c=logEvent(c,t,vm,'request clear');
                if returnMargin(c.relay,vm,t,x)>=0
                    c.mode.normalSince=t;
                    if strcmp(c.mode.name,'backup'), c=logEvent(c,t,vm,'return start'); end
                else
                    c.mode.normalSince=NaN;
                end
            end
        case 3
            c.relayEnabled=true;
            c=logEvent(c,t,vm,'relay enabled');
        case 4
            % A simultaneous request crossing can invalidate this timer.
            if c.requested && ~strcmp(c.mode.name,'backup')
                [x,c]=switchMode(t,x,v,c,'backup');
            elseif ~c.requested && strcmp(c.mode.name,'backup') && ...
                    ~isnan(c.mode.normalSince) && returnMargin(c.relay,vm,t,x)>-1e-8
                [x,c]=switchMode(t,x,v,c,'online');
            end
        case 5
            n=c.mode.lastSchedule+1;
            names={'online','backup','bypass'};
            next=names{1+c.schedule(n,2)};
            c.mode.lastSchedule=n;
            [x,c]=switchMode(t,x,v,c,next);
        case 6
            if strcmp(c.mode.name,'recovery'), [x,c]=switchMode(t,x,v,c,'online'); end
        case 7
            if c.requested || ~strcmp(c.mode.name,'backup'), return; end
            if isnan(c.mode.normalSince)
                c.mode.normalSince=t;
                c=logEvent(c,t,vm,'return start');
            else
                c.mode.normalSince=NaN;
                c=logEvent(c,t,vm,'return reset');
            end
    end
end

function [x,c] = switchMode(t,x,v,c,target)
    old=c.mode.name;
    [c.mode,x]=enterMode(t,abs(v(1)),x,c.p,c.mode,target);
    if ~strcmp(old,c.mode.name), c=logEvent(c,t,abs(v(1)),c.mode.name); end
end

function c = logEvent(c,t,vm,event)
    c.vrtLog(end+1)=struct('time',t,'event',event,'voltage',vm,'mode',c.mode.name);
end

function [m,x] = sampledSupervisor(t,v,x,p,m,r,schedule)
% Combine the EMT time-voltage envelope with the paper's UPS transition resets.
% An explicit mode schedule overrides automatic trips for controlled experiments.
    target = m.name;
    if ~isempty(schedule)
        k = find(schedule(:,1)<=t+1e-10,1,'last');
        if ~isempty(k) && k>m.lastSchedule
            names = {'online','backup','bypass'};
            target = names{schedule(k,2)+1}; m.lastSchedule = k;
        end
    else
        outside = v<r.band(1) || v>r.band(2);
        if outside && isnan(m.abnormalSince), m.abnormalSince=t; end
        if ~outside, m.abnormalSince=NaN; end
        tau=0;
        if outside, tau=t-m.abnormalSince; end
        [low,high] = envelopeAt(r,tau);
        request = t>=r.enable && (v<low || v>high);
        if request
            m.normalSince=NaN;
            if isnan(m.requestSince), m.requestSince=t; end
            if t-m.requestSince>=r.delay-1e-10, target='backup'; end
        else
            m.requestSince=NaN;
            if strcmp(m.name,'backup')
                if returnMargin(r,v,t,x)<0
                    m.normalSince=NaN;
                else
                    if isnan(m.normalSince), m.normalSince=t; end
                    if t-m.normalSince>=r.reconnect-1e-10, target='online'; end
                end
            end
        end
    end
    if strcmp(target,'recovery') && strcmp(m.name,'recovery') && ...
            m.ibat0+p.ramp*(t-m.time)>=0
        target='online';
    end
    [m,x]=enterMode(t,v,x,p,m,target);
end

function [m,x] = enterMode(t,v,x,p,m,target)
% Contactor transitions preserve capacitor energies and reset the relevant PIs.
    old=m.name;
    if strcmp(target,'online') && strcmp(old,'backup'), target='recovery'; end
    if strcmp(old,target), return; end
    if strcmp(target,'recovery')
        [~,a]=powerBalances(t,x(1:9),p,v,0,m);
        m.ibat0=a.iBat;
        x(5)=0;
    end
    if strcmp(old,'backup'), x(6)=0; end
    if strcmp(target,'backup'), x(5)=0; end
    if strcmp(old,'bypass') || strcmp(target,'bypass'), x(7)=0; end
    m.name=target; m.time=t;
end

function y = envelope(table,t)
    k=find(table(:,1)<=t,1,'last');
    if isempty(k), y=table(1,2); return; end
    if k==size(table,1), y=table(end,2); return; end
    w=(t-table(k,1))/(table(k+1,1)-table(k,1));
    y=table(k,2)+w*(table(k+1,2)-table(k,2));
end
