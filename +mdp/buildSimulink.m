function mdl = buildSimulink(model,times,filename,options)
%BUILDSIMULINK Generate a normal-mode Simulink model from an mdp.simulate case.
%   mdl = mdp.buildSimulink(model,times,'my_grid.slx');
%   out = sim(mdl); descriptor = out.yout.getElement(1).Values;
% The SLX stores its own case and schedule. The MatDynPower code must remain
% on the MATLAB path. Use a new file name when generating a revised case.
    if nargin<3 || isempty(filename), filename='mdp_grid.slx'; end
    if nargin<4, options=struct(); end
    if isempty(ver('simulink'))
        error('mdp:SimulinkRequired','Generating an SLX requires Simulink.');
    end
    [folder,mdl,extension]=fileparts(char(filename));
    if isempty(extension), extension='.slx'; end
    if isempty(folder), folder=pwd; end
    if ~strcmpi(extension,'.slx') || ~isvarname(mdl) || ~isfolder(folder)
        error('mdp:SimulinkFile','Use an existing directory and a valid MATLAB name with extension .slx.');
    end
    file=fullfile(folder,[mdl extension]);
    if isfile(file) || bdIsLoaded(mdl) || ~isempty(which(mdl))
        error('mdp:SimulinkExists','%s already exists, is loaded, or shadows a MATLAB path entry. Choose another name.',mdl);
    end
    argumentsSupported={'RelTol','AbsTol','MaxStep'};
    if ~isstruct(options) || ~isscalar(options) || ~all(ismember(fieldnames(options),argumentsSupported))
        error('mdp:SimulinkOptions','Supported options are scalar RelTol, AbsTol and MaxStep.');
    end
    rel=setting(options,'RelTol',1e-6); ab=setting(options,'AbsTol',1e-8);
    cap=setting(options,'MaxStep',Inf);
    validateattributes(rel,{'numeric'},{'scalar','real','finite','positive'});
    validateattributes(ab,{'numeric'},{'scalar','real','finite','positive'});
    validateattributes(cap,{'numeric'},{'scalar','real','positive'});
    if isinf(cap), step='auto'; else, step=number(cap); end
    plan=mdp.prepareSimulink(model,times);
    load_system('simulink');
    new_system(mdl);
    try
        ws=get_param(mdl,'ModelWorkspace');
        assignin(ws,'mdpCase',mdp.simulinkCase(model,'pack'));
        assignin(ws,'mdpTimes',times(:));
        set_param(mdl,'SimulationMode','normal','SolverType','Variable-step','Solver','ode15s', ...
            'StartTime',number(times(1)),'StopTime',number(times(end)), ...
            'RelTol',number(rel),'AbsTol',number(ab),'MaxStep',step, ...
            'OutputOption','SpecifiedOutputTimes','OutputTimes',mat2str(times(:).',17), ...
            'SaveOutput','on','OutputSaveName','yout','SaveFormat','Dataset', ...
            'ReturnWorkspaceOutputs','on');
        makeSchedule([mdl '/Scheduled events'],plan);
        makeDevices([mdl '/Devices'],plan);
        add_block('simulink/User-Defined Functions/Level-2 MATLAB S-Function', ...
            [mdl '/Network DAE'],'FunctionName','mdpNetworkSfun', ...
            'Position',[285 100 440 205], ...
            'Description','Solve device algebraic rows and bus KCL. Evaluate the shared device differential rows and terminal currents.');
        link(mdl,'Scheduled events/1','Network DAE/2');
        link(mdl,'Devices/1','Network DAE/1');
        link(mdl,'Network DAE/1','Devices/1');
        link(mdl,'Network DAE/2','Devices/2');
        link(mdl,'Network DAE/3','Devices/3');
        port(mdl,'z','Outport',1,[555 260 585 274]);
        port(mdl,'portCurrent','Outport',2,[555 310 585 324]);
        link(mdl,'Network DAE/1','z/1');
        link(mdl,'Network DAE/3','portCurrent/1');
        add_block('built-in/SubSystem',[mdl '/Network topology'], ...
            'Position',[50 260 195 305], ...
            'OpenFcn',['mdp.plotNetwork(getVariable(' ...
                       'get_param(bdroot(gcb),''ModelWorkspace''),''mdpCase''));'], ...
            'Description','Double-click to view buses, branch records and device terminals.');
        % Catch parameter, port-width and sample-time errors before saving.
        set_param(mdl,'SimulationCommand','update');
        save_system(mdl,file);
    catch failure
        close_system(mdl,0);
        rethrow(failure);
    end
end

function makeSchedule(sys,plan)
    add_block('built-in/SubSystem',sys,'Position',[45 155 190 205]);
    events=plan.eventTimes; n=numel(events);
    port(sys,'Stage','Outport',1,[410 65 440 79]);
    if n==0
        add_block('simulink/Sources/Constant',[sys '/Initial stage'], ...
            'Value','0','Position',[45 55 100 85]);
        link(sys,'Initial stage/1','Stage/1');
        return
    end
    if n>1
        add_block('simulink/Math Operations/Sum',[sys '/Stage index'], ...
            'Inputs',num2str(n),'Position',[315 50 345 max(85,25*n)]);
        link(sys,'Stage index/1','Stage/1');
    end
    schedule=plan.a.model.events;
    for k=1:n
        label=sprintf('Event %d',k);
        hits=find(abs([schedule.time]-events(k))<=max(2e-12,64*eps(max(1,abs(events(k))))));
        details=cell(numel(hits),1);
        for j=1:numel(hits)
            event=schedule(hits(j)); action=event.action;
            text=char(action.type);
            if isfield(event,'name') && ~isempty(event.name), text=char(event.name); end
            if isfield(action,'bus'), text=sprintf('%s at bus %g',text,action.bus); end
            if j==1, label=[label ' ' strrep(text,'/','_')]; end
            if isfield(action,'zOhm'), text=sprintf('%s, Z = %s ohm',text,mat2str(action.zOhm)); end
            details{j}=text;
        end
        y=30+55*(k-1);
        add_block('simulink/Sources/Step',[sys '/' label],'Time',number(events(k)), ...
            'Description',strjoin(details,newline),'Before','0','After','1','SampleTime','0', ...
            'Position',[60 y 110 y+25]);
        if n==1, dest='Stage/1'; else, dest=sprintf('Stage index/%d',k); end
        link(sys,[label '/1'],dest);
    end
end

function makeDevices(sys,plan)
    add_block('built-in/SubSystem',sys,'Position',[545 100 695 205]);
    a=plan.a; nDiff=nnz(~a.algebraic); nPort=sum(cellfun(@numel,a.ports));
    signals={'Descriptor','Rates','Currents'};
    used=[any(cellfun(@numel,a.index)) || nPort>0, nDiff>0, nPort>0];
    for q=1:3
        y=30+45*q;
        port(sys,signals{q},'Inport',q,[20 y 50 y+14]);
        receiver=['Publish ' signals{q}];
        if used(q)
            add_block('simulink/Signal Routing/Goto',[sys '/' receiver], ...
                'GotoTag',signals{q},'Position',[90 y-4 185 y+18]);
        else
            receiver=['Unused ' signals{q}];
            add_block('simulink/Sinks/Terminator',[sys '/' receiver],'Position',[90 y-3 108 y+16]);
        end
        link(sys,[signals{q} '/1'],[receiver '/1']);
    end
    stateBlocks={}; startDiff=0; startPort=0;
    for k=1:numel(a.names)
        d=a.model.devices{k}; ix=a.index{k}; bus=a.ports{k};
        diff=ix(~a.algebraic(ix)); nx=numel(diff); np=numel(bus);
        % Include the original device index even when two names sanitize alike.
        name=sprintf('d%03d_%s',k,matlab.lang.makeValidName(a.names{k}));
        sub=[sys '/' name]; y=50+145*(k-1);
        description=sprintf('%s. External bus order %s.',a.names{k},mat2str(d.bus(:).'));
        if isfield(d,'sourceId')
            description=sprintf('%s RAW device ID %s.',description,char(string(d.sourceId)));
        end
        if isfield(d,'modelNames')
            description=sprintf('%s DYR models: %s.',description,strjoin(d.modelNames,', '));
        end
        if isfield(d,'variableNames') && ~isempty(d.variableNames)
            description=[description ' Device variable order: ' char(strjoin(string(d.variableNames(:)),', ')) '.'];
        end
        add_block('built-in/SubSystem',sub,'Position',[455 y 675 y+85], ...
            'Description',[description ' Voltage and current channels use real components followed by imaginary components.']);
        q=0;
        if nx
            q=q+1; feed(sys,name,sub,'Rates',q,k,y);
            select(sub,'Local rates','Rates',startDiff+(1:nx),nDiff,[150 40 235 70]);
            add_block('simulink/Continuous/Integrator',[sub '/Device states'], ...
                'InitialCondition',mat2str(plan.z0(diff),17),'Position',[305 35 355 75]);
            port(sub,'x','Outport',1,[420 50 450 64]);
            link(sub,'Local rates/1','Device states/1');
            link(sub,'Device states/1','x/1');
            stateBlocks{end+1}=name; %#ok<AGROW>
        end
        if ~isempty(ix) || np
            q=q+1; feed(sys,name,sub,'Descriptor',q,k,y);
            rows=[ix;a.vr(bus);a.vi(bus)];
            select(sub,'Variables and terminal V','Descriptor',rows,numel(plan.z0),[150 130 265 163]);
            scope(sub,'Device variables and voltage','Variables and terminal V',[355 125 395 165]);
        end
        if np
            q=q+1; feed(sys,name,sub,'Currents',q,k,y);
            p=startPort+(1:np);
            select(sub,'Terminal currents','Currents',[p,p+nPort],2*nPort,[150 217 265 250]);
            scope(sub,'Terminal current','Terminal currents',[355 210 395 250]);
        end
        startDiff=startDiff+nx; startPort=startPort+np;
    end
    port(sys,'x','Outport',1,[890 70 920 84]);
    if isempty(stateBlocks)
        % Give a purely algebraic case a continuous clock. Its value is
        % ignored by the device equations, as in mdp.simulate.
        add_block('simulink/Sources/Constant',[sys '/Clock rate'], ...
            'Value','1','Position',[670 65 715 90]);
        add_block('simulink/Continuous/Integrator',[sys '/Clock'], ...
            'InitialCondition','0','Position',[755 65 790 90]);
        link(sys,'Clock rate/1','Clock/1');
        link(sys,'Clock/1','x/1');
    elseif numel(stateBlocks)==1
        link(sys,[stateBlocks{1} '/1'],'x/1');
    else
        add_block('simulink/Signal Routing/Mux',[sys '/Packed states'], ...
            'Inputs',num2str(numel(stateBlocks)),'Position',[765 65 775 max(115,50+16*numel(stateBlocks))]);
        for k=1:numel(stateBlocks)
            link(sys,[stateBlocks{k} '/1'],sprintf('Packed states/%d',k));
        end
        link(sys,'Packed states/1','x/1');
    end
end

function feed(sys,name,sub,signal,q,k,y)
    tag=sprintf('%s %d',signal,k); pos=y+27*(q-1);
    add_block('simulink/Signal Routing/From',[sys '/' tag], ...
        'GotoTag',signal,'Position',[285 pos 380 pos+20]);
    port(sub,signal,'Inport',q,[40 25+80*q 70 39+80*q]);
    link(sys,[tag '/1'],sprintf('%s/%d',name,q));
end

function select(sys,name,source,indices,width,pos)
    add_block('simulink/Signal Routing/Selector',[sys '/' name], ...
        'NumberOfDimensions','1','IndexMode','One-based', ...
        'IndexOptionArray',{'Index vector (dialog)'}, ...
        'IndexParamArray',{mat2str(indices(:).')}, ...
        'InputPortWidth',num2str(width),'Position',pos);
    link(sys,[source '/1'],[name '/1']);
end

function scope(sys,name,source,pos)
    add_block('simulink/Sinks/Scope',[sys '/' name],'Position',pos);
    link(sys,[source '/1'],[name '/1']);
end

function port(sys,name,type,index,pos)
    add_block(['built-in/' type],[sys '/' name],'Port',num2str(index),'Position',pos);
end

function link(sys,from,to)
    add_line(sys,from,to,'autorouting','on');
end

function s=number(v)
    s=sprintf('%.17g',v);
end

function value=setting(options,name,default)
    value=default;
    if isfield(options,name), value=options.(name); end
end
