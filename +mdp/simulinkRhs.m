function [z,dx,portRI] = simulinkRhs(t,x,stage,plan)
%SIMULINKRHS Solve index-1 constraints and evaluate the differential rows.
% Inputs and outputs are real vectors. Algebraic variables and bus voltage
% components in z follow mdp.assemble ordering; dx contains differential
% rows only. portRI is [real(I);imag(I)], in device and then port order.
    a = plan.stages{stage+1};
    diffRows = ~a.algebraic;
    evalTime = t;
    if stage<numel(plan.eventTimes) && t>=plan.eventTimes(stage+1)
        % A solver can evaluate a minor step on the earlier side of a
        % scheduled hit before the Step blocks commit the next stage.
        knot = plan.eventTimes(stage+1);
        evalTime = knot-8*eps(max(1,abs(knot)));
    end
    z = plan.z0;
    if any(diffRows), z(diffRows)=x(:); end
    z = mdp.consistent(evalTime,z,a);
    [f,currents] = mdp.equations(evalTime,z,a);
    if any(diffRows)
        dx = full(a.M(diffRows,diffRows)\f(diffRows));
    else
        dx = 0; % Simulink represents an unused signal by a scalar placeholder.
    end
    current = vertcat(currents{:});
    if isempty(current)
        portRI = 0;
    else
        portRI = [real(current);imag(current)];
    end
end
