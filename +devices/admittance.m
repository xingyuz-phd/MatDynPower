function d = admittance(name,buses,Y)
% Passive one- or multiport element. Current into the grid is -Y*vPorts.
% All values use the common network base. Bus ordering is the row order of Y.
    if nargin==0
        d.dae=@evaluate;
        return
    end
    buses=buses(:); n=numel(buses);
    validateattributes(Y,{'numeric'},{'2d','size',[n n],'finite'});
    d.name=char(name); d.bus=buses;
    d.x0=zeros(0,1); d.M=sparse(0,0); d.alg=false(0,1);
    d.context=struct('Y',Y); d.evaluate=@evaluate;
end

function [f,i]=evaluate(~,~,v,c)
    f=zeros(0,1); i=-c.Y*v;
end
