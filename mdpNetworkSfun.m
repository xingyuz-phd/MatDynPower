function mdpNetworkSfun(block)
%MDPNETWORKSFUN Normal-mode Simulink interface to the shared network DAE.
% The model workspace stores data only. Resolve callbacks from the active
% checkout once per setup and keep the plan with this block instance.
% Derivative evaluation is pure so rejected steps and solver retries do not
% alter the model or its event history.
    ws = get_param(bdroot(block.BlockHandle),'ModelWorkspace');
    model = mdp.simulinkCase(getVariable(ws,'mdpCase'),'unpack');
    plan = mdp.prepareSimulink(model,getVariable(ws,'mdpTimes'));
    nDiff = nnz(~plan.a.algebraic);
    nPorts = sum(cellfun(@numel,plan.a.ports));
    block.NumDialogPrms = 0;
    block.NumInputPorts = 2;
    block.NumOutputPorts = 3;
    block.SetPreCompInpPortInfoToDynamic;
    block.SetPreCompOutPortInfoToDynamic;
    for k = 1:2
        block.InputPort(k).DatatypeID = 0;
        block.InputPort(k).Complexity = 'Real';
        block.InputPort(k).DirectFeedthrough = true;
    end
    block.InputPort(1).Dimensions = max(1,nDiff);
    block.InputPort(2).Dimensions = 1;
    widths = [numel(plan.z0),max(1,nDiff),max(1,2*nPorts)];
    for k = 1:3
        block.OutputPort(k).DatatypeID = 0;
        block.OutputPort(k).Complexity = 'Real';
        block.OutputPort(k).Dimensions = widths(k);
    end
    block.SampleTimes = [0 0];
    block.SimStateCompliance = 'DefaultSimState';
    block.RegBlockMethod('Outputs',@(runtime) outputs(runtime,plan));
end

function outputs(block,plan)
    [z,dx,current] = mdp.simulinkRhs(block.CurrentTime, ...
        block.InputPort(1).Data,block.InputPort(2).Data,plan);
    block.OutputPort(1).Data = z;
    block.OutputPort(2).Data = dx;
    block.OutputPort(3).Data = current;
end
