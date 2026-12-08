function d = recoveringLoad(name,bus,V0,demand,tau)
%RECOVERINGLOAD First-order conductance with a complex algebraic load current.
% V0 is the terminal phasor in pu. Demand is a conductance on the network
% base and tau is the recovery time in seconds.
    if nargin==0
        d.fromOperatingPoint=@fromOperatingPoint;
        d.massMatrix=@buildMassMatrix;
        d.dae=@equations;
        return
    end
    d=fromOperatingPoint(name,bus,V0,demand,tau);
end

function d=fromOperatingPoint(name,bus,V0,demand,tau)
    validateattributes(V0,{'numeric'},{'scalar','finite'});
    validateattributes(demand,{'numeric'},{'scalar','real','finite','nonnegative'});
    d.name=char(name); d.bus=bus;
    % At equilibrium g=demand and the load current is g*V0.
    i0=demand*V0;
    d.x0=[demand;real(i0);imag(i0)];
    d.variableNames={'g','iReal','iImag'};
    [d.M,d.alg]=buildMassMatrix(tau);
    d.context=struct('demand',demand);
    d.evaluate=@equations;
end

function [M,alg]=buildMassMatrix(tau)
    validateattributes(tau,{'numeric'},{'scalar','real','finite','positive'});
    M=diag([tau,0,0]); alg=[false;true;true];
end

function [f,injected]=equations(~,x,v,c)
    current=complex(x(2),x(3));
    mismatch=x(1)*v(1)-current;
    f=[c.demand-x(1);real(mismatch);imag(mismatch)];
    injected=-current;
end
