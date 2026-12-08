function model = simulinkCase(model,operation)
%SIMULINKCASE Pack or restore evaluator names for a portable SLX snapshot.
% Built-in models expose their file-local DAE through the public device
% constructor. A user-defined evaluator may be a named MATLAB path function.
% Cases store numerical data and function names, never saved local handles.
    switch operation
        case 'pack'
            factories = {'devices.admittance','devices.voltageSource','devices.recoveringLoad', ...
                         'devices.synchronousMachine','devices.dataCenter'};
            evaluators = cell(size(factories));
            for j = 1:numel(factories)
                definition = feval(factories{j});
                evaluators{j} = definition.dae;
            end
            for k = 1:numel(model.devices)
                d = model.devices{k};
                idx = find(cellfun(@(fn) isequal(fn,d.evaluate),evaluators),1);
                if ~isempty(idx)
                    d.evaluate = struct('factory',factories{idx});
                else
                    name = func2str(d.evaluate);
                    if isempty(regexp(name,'^[a-zA-Z]\w*(\.[a-zA-Z]\w*)*$','once')) || ...
                            isempty(which(name)) || ~isequal(str2func(name),d.evaluate)
                        error('mdp:SimulinkEvaluator', ...
                            ['Cannot save the evaluator for "%s". Expose it as a named ' ...
                             'MATLAB function and keep the device parameters in its context.'],d.name);
                    end
                    d.evaluate = struct('functionName',name);
                end
                model.devices{k} = d;
            end
            requirePlainData(model,'model');
        case 'unpack'
            for k = 1:numel(model.devices)
                d = model.devices{k};
                if isfield(d.evaluate,'factory')
                    definition = feval(d.evaluate.factory);
                    d.evaluate = definition.dae;
                else
                    name = d.evaluate.functionName;
                    if isempty(which(name))
                        error('mdp:SimulinkEvaluator','Add %s to the MATLAB path to run device "%s".',name,d.name);
                    end
                    d.evaluate = str2func(name);
                end
                model.devices{k} = d;
            end
        otherwise
            error('mdp:SimulinkSnapshot','Expected pack or unpack.');
    end
end

function requirePlainData(value,field)
    if isnumeric(value) || islogical(value) || ischar(value) || isstring(value)
        return
    elseif iscell(value)
        for k=1:numel(value), requirePlainData(value{k},field); end
    elseif isstruct(value)
        names = fieldnames(value);
        for k=1:numel(value)
            for j=1:numel(names)
                requirePlainData(value(k).(names{j}),[field '.' names{j}]);
            end
        end
    else
        error('mdp:SimulinkSnapshot', ...
            'Store numeric, logical, text, struct or cell data in %s. Found %s.',field,class(value));
    end
end
