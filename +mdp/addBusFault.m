function model = addBusFault(model,bus,zOhm,tOn,tOff)
%ADDBUSFAULT Schedule a balanced three-phase bus fault and its clearing.
% bus is the external RAW number. zOhm is the nonzero per-phase impedance
% in ohms. Times are in seconds. The pre-fault network is left intact.
    validateattributes(bus,{'numeric'},{'scalar','real','finite','integer'});
    validateattributes(zOhm,{'numeric'},{'scalar','finite','nonzero'});
    validateattributes(tOn,{'numeric'},{'scalar','real','finite','nonnegative'});
    validateattributes(tOff,{'numeric'},{'scalar','real','finite','>',tOn});
    if ~isfield(model,'systemMVA') || ~isfield(model,'topology') || ...
            ~isfield(model.topology,'buses')
        error('mdp:FaultBase','Specify model.systemMVA and topology.buses with RAW bus numbers and base kV.');
    end
    buses=model.topology.buses;
    row=find([buses.i]==bus);
    if numel(row)~=1 || ~ismember(bus,model.busIDs)
        error('mdp:FaultBus','Unknown or ambiguous fault bus %g.',bus);
    end
    validateattributes(model.systemMVA,{'numeric'},{'scalar','real','finite','positive'});
    baseKV=buses(row).basekv;
    validateattributes(baseKV,{'numeric'},{'scalar','real','finite','positive'});
    y=(baseKV^2/model.systemMVA)/zOhm;
    if ~isfinite(y), error('mdp:FaultImpedance','Fault admittance exceeds the supported range.'); end

    if ~isfield(model,'events') || isempty(model.events)
        model.events=struct('time',{},'name',{},'action',{});
    end
    n=numel(model.events);
    % Assign individual fields so cases with existing callback events keep them.
    model.events(n+1).time=tOn;
    model.events(n+1).name='fault on';
    model.events(n+1).action=struct('type','busShunt','bus',bus,'deltaY',y,'zOhm',zOhm);
    model.events(n+2).time=tOff;
    model.events(n+2).name='fault cleared';
    model.events(n+2).action=struct('type','busShunt','bus',bus,'deltaY',-y,'zOhm',zOhm);
    [~,order]=sort([model.events.time]);
    model.events=model.events(order);
end
