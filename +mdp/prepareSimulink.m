function plan = prepareSimulink(model,times)
%PREPARESIMULINK Compile a fixed-layout descriptor model for normal-mode simulation.
% The generated diagram integrates differential rows. Each scheduled stage
% supplies the network and device contexts for its index-1 algebraic solve.
    validateattributes(times,{'numeric'},{'vector','real','finite','nonempty'});
    times = times(:);
    if numel(times)<2 || any(diff(times)<=0)
        error('mdp:SimulinkTime','Supply at least two strictly increasing output times.');
    end

    a = mdp.assemble(model);
    for k = 1:numel(model.devices)
        d = model.devices{k};
        if (isfield(d,'guards') && ~isempty(d.guards)) || ...
                (isfield(d,'settle') && ~isempty(d.settle))
            error('mdp:SimulinkGuards', ...
                ['Device "%s" requests a discrete guard or settlement callback. ' ...
                 'This Simulink backend supports scheduled, state-independent actions only.'],d.name);
        end
    end

    plan.eventTimes = zeros(0,1);
    plan.stages = {a};
    if isfield(model,'events') && ~isempty(model.events)
        events = model.events;
        eventTimes = [events.time];
        if numel(eventTimes)~=numel(events) || ~isreal(eventTimes) || any(~isfinite(eventTimes))
            error('mdp:EventTime','Each scheduled event needs a real, finite scalar time.');
        end
        [~,order] = sort(eventTimes);
        events = events(order);
        start = times(1);
        stop = times(end);
        % mdp.simulate starts from the supplied model at times(1); it does
        % not replay events before that instant. Coincident edits retain order.
        first = find([events.time]>=start-eventTolerance(start),1);
        while ~isempty(first) && first<=numel(events)
            t = events(first).time;
            if t>stop+eventTolerance(stop), break; end
            if abs(t-start)<=eventTolerance(start), t=start; end
            if abs(t-stop)<=eventTolerance(stop), t=stop; end
            last = first;
            while last<numel(events) && abs(events(last+1).time-t)<=eventTolerance(t)
                last = last+1;
            end
            changed = false;
            for j = first:last
                event = events(j);
                if ~isfield(event,'action') || ~isstruct(event.action) || ...
                        ~isfield(event.action,'type') || ...
                        ~any(strcmp(event.action.type,{'busShunt','deviceTrip','setDeviceField','breakpoint'}))
                    error('mdp:SimulinkEvent', ...
                        ['Event at %.12g s needs a supported declarative action. ' ...
                         'Arbitrary apply callbacks may read or reset continuous states.'],t);
                end
                if ~strcmp(event.action.type,'breakpoint')
                    model = mdp.applyEvent(event,t,model,cell(size(model.devices)));
                    changed = true;
                end
            end
            if changed, a=mdp.assemble(model); end
            if t==start
                plan.stages{1}=a;
            else
                plan.eventTimes(end+1,1)=t;
                plan.stages{end+1,1}=a;
            end
            first = last+1;
        end
    end

    plan.a = plan.stages{1};
    plan.z0 = mdp.consistent(times(1),plan.a.z0,plan.a);
end

function tol = eventTolerance(t)
    tol = max(2e-12,64*eps(max(1,abs(t))));
end
