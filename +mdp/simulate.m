function r = simulate(model,times,options)
%SIMULATE Integrate assembled index-1 component/network DAEs using ode15s.
% Output is sampled on times, with post-transition values at event times.
    if nargin<3, options=struct(); end
    times=times(:);
    if isempty(times) || ~isreal(times) || any(~isfinite(times)) || any(diff(times)<=0)
        error('mdp:Time','Output times must be real, finite and strictly increasing.');
    end
    rel=option(options,'RelTol',1e-6); ab=option(options,'AbsTol',1e-8);
    maxStep=option(options,'MaxStep',inf);
    octave=exist('OCTAVE_VERSION','builtin')~=0;
    if ~isscalar(maxStep) || maxStep<=0 || isnan(maxStep)
        error('mdp:MaxStep','MaxStep must be positive.');
    end
    events=struct('time',{},'apply',{});
    if isfield(model,'events') && ~isempty(model.events)
        events=model.events;
        if any(~isfinite([events.time])), error('mdp:EventTime','Invalid scheduled time.'); end
        [~,order]=sort([events.time]); events=events(order);
    end
    a=mdp.assemble(model); layout=a; z=a.z0;
    t=times(1); finalTime=times(end); tol=@(s) max(2e-12,64*eps(max(1,abs(s))));
    ne=numel(events); next=1;
    while next<=ne && events(next).time<t-tol(t), next=next+1; end
    row=1; n=numel(times); nd=numel(model.devices);
    r=struct('t',times,'busIDs',model.busIDs(:),'V',complex(zeros(n,numel(a.vr))), ...
        'devices',{cell(nd,1)},'eventLog',{cell(0,2)},'initialResidual',NaN,'maxAlgebraicResidual',0);
    for k=1:nd
        r.devices{k}=struct('name',a.names{k},'bus',model.devices{k}.bus(:), ...
            'x',zeros(n,numel(a.index{k})),'current',complex(zeros(n,numel(a.ports{k}))), ...
            'context',{cell(n,1)});
        r.devices{k}.algebraic=model.devices{k}.alg(:);
        if isfield(model.devices{k},'variableNames')
            r.devices{k}.variableNames=model.devices{k}.variableNames;
        end
    end
    % A sampled controller only sees accepted trajectory samples. Integrate
    % open loop to the next boundary, discard the part after the first
    % switch, restore KCL and restart. Never mutate a relay in an RHS call.
    ticks=find(cellfun(@(d) isfield(d,'tick'),model.devices));
    clocks=zeros(nd,1); steps=zeros(nd,1); origin=t;
    for ii=reshape(ticks,1,[])
        steps(ii)=model.devices{ii}.tickStep;
        r.devices{ii}.vrtTrace=[];
    end
    repeats=0;
    applyScheduled();
    [z,slope,r.initialResidual]=settle(t,z,a);
    tickAtBoundary();
    record(t,z); row=row+1;
    while t<finalTime-tol(finalTime)
        stop=finalTime;
        if next<=ne, stop=min(stop,events(next).time); end
        for ii=reshape(ticks,1,[])
            clocked=a.model.devices{ii};
            finish=clocked.nextTickEvent(clocked.context);
            if finish>t+tol(t), stop=min(stop,finish); end
        end
        if ~isempty(ticks) && next>1
            % Bound speculative work during the disturbance and restoration.
            elapsed=t-events(next-1).time;
            if elapsed<2.5, stop=min(stop,t+.65);
            elseif elapsed<5, stop=min(stop,t+1.5); end
        end
        first=t; segment=a;
        [~,~,mapping]=guardValues(t,z,segment);
        dummy=all(a.algebraic); mass=a.M; zstart=z; dzstart=slope;
        if dummy
            % A purely algebraic network uses a private clock to integrate
            % time-dependent forcing and localize its events with the same solver.
            mass=blkdiag(mass,1); zstart=[z;0]; dzstart=[slope;1];
        end
        opts=odeset('Mass',mass,'MassSingular','yes','MStateDependence','none', ...
            'InitialSlope',dzstart,'Jacobian',@jacAt,'RelTol',rel,'AbsTol',ab, ...
            'MaxStep',min(maxStep,stop-first));
        if ~isempty(mapping), opts=odeset(opts,'Events',@rootsAt); end
        span=[first stop];
        if octave
            % Octave has no deval. Request the output grid directly, with
            % finer sampling for guard interpolation near topology jumps.
            span=octaveGrid(first,stop,times);
            if ~isempty(ticks)
                for ii=reshape(ticks,1,[])
                    span=[span;clockGrid(ii,stop)]; %#ok<AGROW>
                end
                span=sort(span);
                span=span([true;diff(span)>1e-11]); span(end)=stop;
            end
        end
        sol=ode15s(@rightHand,span,zstart,opts);
        % A stiff, nearly stationary segment can exhaust the NDF step-size
        % controller before its next scheduled switch. Retry once from exactly
        % the same consistent state, with smaller steps and order at most two.
        % A located relay crossing is a successful segment boundary.
        located=isfield(sol,'xe') && ~isempty(sol.xe);
        if ~located && sol.x(end)<stop-tol(stop)
            cap=min(maxStep,stop-first)/3;
            retryOpts=odeset(opts,'MaxStep',cap,'InitialStep',cap/4,'MaxOrder',2);
            sol=ode15s(@rightHand,span,zstart,retryOpts);
        end
        ids=[]; at=stop;
        if isfield(sol,'xe') && ~isempty(sol.xe)
            if octave && ~dummy, sol=refineCrossing(sol,segment); end
            at=sol.xe(1);
            ids=unique(sol.ie(abs(sol.xe-at)<=tol(at)),'stable');
        end
        if abs(at-stop)<=tol(stop), at=stop; end
        changes=[]; staged=cell(nd,1);
        if ~isempty(ticks)
            % All clocks see the same pre-switch solution. If two clocks
            % propose different boundaries, consume only their common prefix.
            endpointTime=at;
            for ii=reshape(ticks,1,[])
                staged{ii}=evaluateTicks(ii,endpointTime,sol);
                when=staged{ii}.when;
                if ~isempty(when) && when<at-tol(at)
                    at=when; ids=[];
                end
            end
            for ii=reshape(ticks,1,[])
                if ~isempty(staged{ii}.trace) && staged{ii}.trace(end,1)>at+tol(at)
                    staged{ii}=evaluateTicks(ii,at+2*tol(at),sol);
                end
                if ~isempty(staged{ii}.when), changes(end+1)=ii; end %#ok<AGROW>
            end
        end
        if sol.x(end)<at-tol(at)
            error('mdp:Integration','ode15s stopped at %.12g before %.12g.',sol.x(end),at);
        end
        last=row-1;
        while last<n && times(last+1)<at-tol(at), last=last+1; end
        if last>=row
            samples=sampleSolution(sol,times(row:last),octave); samples=samples(1:numel(z),:);
            for col=1:size(samples,2)
                record(times(row),samples(:,col)); row=row+1;
            end
        end
        endpoint=sampleSolution(sol,min(at,sol.x(end)),octave); z=endpoint(1:numel(z)); t=at;
        if isfield(options,'Progress') && options.Progress
            fprintf('Segment %.9f to %.9f s, guards %s\n',first,t,mat2str(ids));
        end
        if t<=first+tol(t), repeats=repeats+1; else, repeats=0; end
        if repeats>12
            error('mdp:Chatter','Repeated event at %.12g. Re-arm the guard in its transition.',t);
        end
        % Local crossings use pre-event ports. Scheduled edits at the same time
        % then take precedence. Settling after KCL catches jump-induced trips.
        v=complex(z(a.vr),z(a.vi));
        for ii=reshape(ticks,1,[])
            acceptTicks(ii,staged{ii});
        end
        for ii=changes
            switchTick(ii);
        end
        for ie=ids(:).'
            k=mapping(ie,1); g=mapping(ie,2); d=a.model.devices{k};
            [x,d.context]=d.transition(g,t,z(a.index{k}),v(a.ports{k}),d.context);
            z(a.index{k})=x(:); a.model.devices{k}=d;
            r.eventLog(end+1,:)={t,sprintf('%s guard %d',a.names{k},g)};
        end
        applyScheduled();
        [z,slope]=settle(t,z,a);
        tickAtBoundary();
        while row<=n && abs(times(row)-t)<=tol(t)
            record(times(row),z); row=row+1;
        end
    end
    if row<=n, error('mdp:Output','Output interval is shorter than the event time tolerance.'); end

    function tt=clockGrid(j,untilTime)
        lastTick=floor((untilTime-origin)/steps(j)+1e-8);
        tt=origin+(clocks(j):lastTick).'*steps(j);
        tt=tt(tt<untilTime-tol(untilTime));
    end

    function batch=evaluateTicks(j,untilTime,solution)
        dev=a.model.devices{j};
        tt=clockGrid(j,untilTime);
        batch=struct('context',dev.context,'when',[],'trace',[]);
        if isempty(tt), return; end
        port=a.ports{j};
        if octave
            jj=interp1(solution.x,1:numel(solution.x),tt,'nearest','extrap');
            assert(all(abs(reshape(solution.x(jj),[],1)-tt)<2e-10),'Missing clock sample.');
            vv=complex(solution.y(a.vr(port),jj),solution.y(a.vi(port),jj)).';
            xx=solution.y(a.index{j},jj);
        else
            vals=deval(solution,tt,[a.vr(port);a.vi(port);a.index{j}]);
            vv=complex(vals(1,:),vals(2,:)).'; xx=vals(3:end,:);
        end
        [batch.context,batch.when,batch.trace]=dev.tick(tt,vv,xx,dev.context);
    end

    function acceptTicks(j,batch)
        a.model.devices{j}.context=batch.context;
        clocks(j)=clocks(j)+size(batch.trace,1);
        r.devices{j}.vrtTrace=[r.devices{j}.vrtTrace;batch.trace];
    end

    function switchTick(j)
        dev=a.model.devices{j}; idx=a.index{j}; port=a.ports{j};
        vv=complex(z(a.vr(port)),z(a.vi(port)));
        [z(idx),dev.context]=dev.transition(8,t,z(idx),vv,dev.context);
        a.model.devices{j}=dev;
        r.eventLog(end+1,:)={t,[a.names{j} ' sampled switch']};
    end

    function tickAtBoundary()
        % Sample scheduled jumps on the right side, once per clock tick.
        dirty=false;
        for j=reshape(ticks,1,[])
            time=origin+clocks(j)*steps(j);
            if abs(time-t)>tol(t), continue; end
            dev=a.model.devices{j}; port=a.ports{j};
            vv=complex(z(a.vr(port)),z(a.vi(port)));
            [batch.context,batch.when,batch.trace]=dev.tick(time,vv,z(a.index{j}),dev.context);
            acceptTicks(j,batch);
            if ~isempty(batch.when), switchTick(j); dirty=true; end
        end
        if dirty, [z,slope]=settle(t,z,a); end
    end

    function value=rightHand(time,state)
        % Keep the left-hand forcing at a scheduled discontinuity on this
        % segment. The restart evaluates the right-hand forcing at the knot.
        value=mdp.equations(leftTime(time),state(1:numel(z)),segment);
        if dummy, value=[value;1]; end
    end

    function actual=leftTime(time)
        actual=time;
        if time>=stop && next<=ne && abs(events(next).time-stop)<=tol(stop)
            actual=stop-min((stop-first)/2,8*eps(max(1,abs(stop))));
        end
    end

    function J=jacAt(time,state)
        J=mdp.jacobian(leftTime(time),state(1:numel(z)),segment);
        if dummy, J=blkdiag(J,sparse(1,1)); end
    end

    function [value,terminal,direction]=rootsAt(time,state)
        [value,direction]=guardValues(time,state(1:numel(z)),segment);
        terminal=ones(size(value));
    end

    function applyScheduled()
        while next<=ne && abs(events(next).time-t)<=tol(t)
            event=events(next); local=cell(nd,1);
            for ii=1:nd, local{ii}=z(a.index{ii}); end
            [edited,local]=event.apply(t,a.model,local);
            new=mdp.assemble(edited);
            if ~isequal(layout.names,new.names) || ~isequal(layout.ports,new.ports) || ...
                    ~isequal(layout.M,new.M) || ~isequal(layout.model.busIDs(:),edited.busIDs(:)) || ...
                    ~isequal(layout.index,new.index) || ~isequal(layout.algebraic,new.algebraic)
                error('mdp:EventLayout','Events may change network values and contexts but must preserve DAE layout.');
            end
            a=new;
            for ii=1:nd, z(a.index{ii})=local{ii}(:); end
            label='scheduled event';
            if isfield(event,'name') && ~isempty(event.name), label=char(event.name); end
            r.eventLog(end+1,:)={t,label}; next=next+1;
        end
    end

    function [state,der,res]=settle(time,state,assembly)
        for pass=1:20
            state=mdp.consistent(time,state,assembly);
            vport=complex(state(assembly.vr),state(assembly.vi)); changed=false;
            for ii=1:nd
                device=assembly.model.devices{ii};
                if ~isfield(device,'settle') || isempty(device.settle), continue; end
                ix=assembly.index{ii}; pv=assembly.ports{ii};
                [xx,context,dirty]=device.settle(time,state(ix),vport(pv),device.context);
                if dirty
                    state(ix)=xx(:); device.context=context; assembly.model.devices{ii}=device;
                    changed=true; r.eventLog(end+1,:)={time,[assembly.names{ii} ' discrete update']};
                end
            end
            if ~changed
                a=assembly;
                [state,der,res]=mdp.consistent(time,state,assembly);
                return;
            end
        end
        error('mdp:Chatter','Discrete iteration did not settle at %.12g.',time);
    end

    function record(time,state)
        % Dense-output interpolation can introduce a small algebraic residual.
        state=mdp.consistent(time,state,a);
        [ff,current]=mdp.equations(time,state,a);
        r.maxAlgebraicResidual=max(r.maxAlgebraicResidual,norm(ff(a.algebraic),inf));
        r.V(row,:)=complex(state(a.vr),state(a.vi)).';
        for ii=1:nd
            if ~isempty(a.index{ii}), r.devices{ii}.x(row,:)=state(a.index{ii}).'; end
            if ~isempty(a.ports{ii}), r.devices{ii}.current(row,:)=current{ii}.'; end
            r.devices{ii}.context{row}=a.model.devices{ii}.context;
        end
    end
end

function value=option(o,name,default)
    if isfield(o,name), value=o.(name); else, value=default; end
end

function grid=octaveGrid(t,b,times)
    h=b-t;
    extra=t+[(1e-5:1e-5:min(.005,h)),(.0051:.0001:min(.05,h)), ...
        (.051:.001:min(.5,h)),(.505:.005:h)].';
    v=sort([t;times(times>t & times<b);extra(extra<b);b]);
    grid=v([true;diff(v)>1e-11]); grid(end)=b;
    if numel(grid)<3, grid=[t;t+h/2;b]; end
end

function sol=refineCrossing(sol,a)
    % Octave linearly interpolates event states, which need not satisfy
    % KCL. Project the bracket onto the algebraic manifold, then refine
    % the crossing to avoid resetting a timer twice on solver restart.
    time=sol.xe(1); k=sol.ie(1);
    j=find(sol.x<time,1,'last');
    if isempty(j) || j>=numel(sol.x) || time>=sol.x(j+1)-1e-12, return; end
    lo=sol.x(j); hi=sol.x(j+1);
    zl=sol.y(:,j); zh=sol.y(:,j+1);
    gl=guardValues(lo,zl,a); gh=guardValues(hi,zh,a);
    fl=gl(k); fh=gh(k);
    if fl*fh>=0, return; end
    for it=1:8
        w=-fl/(fh-fl);
        t=lo+w*(hi-lo); z=mdp.consistent(t,zl+w*(zh-zl),a);
        g=guardValues(t,z,a);
        if abs(g(k))<2e-10 || hi-lo<1e-12, break; end
        if sign(g(k))==sign(fl)
            lo=t; zl=z; fl=g(k);
        else
            hi=t; zh=z; fh=g(k);
        end
    end
    sol.xe(abs(sol.xe-time)<2e-12)=t; sol.ye(:,1)=z;
end

function out=sampleSolution(sol,t,octave)
    if ~octave, out=deval(sol,t); return; end
    if isscalar(t) && isfield(sol,'xe') && ~isempty(sol.xe) && abs(sol.xe(1)-t)<2e-11
        out=sol.ye(:,1);
    else
        k=interp1(sol.x,1:numel(sol.x),t,'nearest','extrap');
        assert(all(abs(reshape(sol.x(k),[],1)-t(:))<2e-10),'Missing Octave sample.');
        out=sol.y(:,k);
    end
end

function [value,direction,mapping]=guardValues(t,z,a)
    v=complex(z(a.vr),z(a.vi)); value=[]; direction=[]; mapping=zeros(0,2);
    for k=1:numel(a.model.devices)
        d=a.model.devices{k}; if ~isfield(d,'guards') || isempty(d.guards), continue; end
        [w,dir]=d.guards(t,z(a.index{k}),v(a.ports{k}),d.context);
        if numel(w)~=numel(dir) || ~isreal(w) || any(~isfinite(w)) || any(~ismember(dir,[-1 0 1]))
            error('mdp:Guard','Invalid guard vector for %s.',char(d.name));
        end
        value=[value;w(:)]; direction=[direction;dir(:)]; %#ok<AGROW>
        if nargout>2
            mapping=[mapping;[repmat(k,numel(w),1),(1:numel(w)).']]; %#ok<AGROW>
        end
    end
end
