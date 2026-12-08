function d = voltageSource(name,bus,E,Z)
% Thevenin voltage source behind finite series impedance, on the network base.
    if nargin==0
        d.dae=@evaluate;
        return
    end
    validateattributes(E,{'numeric'},{'scalar','finite'});
    validateattributes(Z,{'numeric'},{'scalar','finite','nonzero'});
    validateattributes(bus,{'numeric'},{'scalar','real','finite'});
    d.name=char(name); d.bus=bus;
    d.x0=zeros(0,1); d.M=sparse(0,0); d.alg=false(0,1);
    d.context=struct('E',E,'Z',Z); d.evaluate=@evaluate;
end

function [f,i]=evaluate(~,~,v,c)
    f=zeros(0,1); i=(c.E-v)/c.Z;
end
