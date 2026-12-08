function [rhs,currents] = equations(t,z,a)
%EQUATIONS Evaluate M*zdot = rhs, including device and nodal equations.
    V=complex(z(a.vr),z(a.vi)); balance=-a.model.Y*V;
    rhs=zeros(size(z)); devices=a.model.devices;
    if nargout>1, currents=cell(numel(devices),1); end
    for k=1:numel(devices)
        d=devices{k}; ix=a.index{k}; ports=a.ports{k};
        [f,injected]=d.evaluate(t,z(ix),V(ports),d.context);
        if numel(f)~=numel(ix) || numel(injected)~=numel(ports) || ~isreal(f)
            error('mdp:PortSize','Equation/current size or type mismatch in %s.',char(d.name));
        end
        rhs(ix)=f(:); injected=injected(:);
        % Multiple ports may terminate at the same bus.
        for j=1:numel(ports)
            p=ports(j); balance(p)=balance(p)+injected(j);
        end
        if nargout>1, currents{k}=injected; end
    end
    rhs(a.vr)=real(balance); rhs(a.vi)=imag(balance);
end
