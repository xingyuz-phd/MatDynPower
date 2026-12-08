function [model,states] = applyEvent(event,t,model,states)
%APPLYEVENT Apply one scheduled edit to a MatDynPower model and its states.
% Declarative actions leave differential states untouched. A custom apply
% callback retains the MATLAB solver's original state-reset interface.
    if ~isfield(event,'action') || isempty(event.action)
        if ~isfield(event,'apply') || ~isa(event.apply,'function_handle')
            error('mdp:Event','A scheduled event needs an action or an apply callback.');
        end
        [model,states] = event.apply(t,model,states);
        return
    end
    action = event.action;
    switch action.type
        case 'busShunt'
            row = find(model.busIDs == action.bus);
            if numel(row) ~= 1 || ~isscalar(action.deltaY) || ~isfinite(action.deltaY)
                error('mdp:Event','A bus shunt needs a known bus and finite per-unit admittance.');
            end
            model.Y(row,row) = model.Y(row,row) + action.deltaY;
        case 'deviceTrip'
            k = action.deviceIndex;
            if ~isfield(model.devices{k}.context,'online')
                error('mdp:Event','Device %s has no online flag.',model.devices{k}.name);
            end
            model.devices{k}.context.online = false;
        case 'setDeviceField'
            k = action.deviceIndex;
            if ~isfield(model.devices{k}.context,action.field)
                error('mdp:Event','Unknown context field %s on %s.',action.field,model.devices{k}.name);
            end
            model.devices{k}.context.(action.field) = action.value;
        case 'breakpoint'
            % Both solvers step to this discontinuity in the input schedule.
        otherwise
            error('mdp:Event','Unknown scheduled action %s.',action.type);
    end
end
