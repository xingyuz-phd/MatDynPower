function report=smallSignal39(c)
%SMALLSIGNAL39 Finite-difference descriptor linearization at the online equilibrium.
% State-triggered switches are inactive. Projection removes the algebraic
% variables. The common angle and idle battery PI remain neutral directions.
    if nargin==0,c=mixedConfig39('AA');end
    [m,study]=makeCase39(c);
    a=mdp.assemble(m); z=a.z0;
    f=mdp.equations(0,z,a); h=eps^(1/3)*(1+abs(z));
    J=spalloc(numel(z),numel(z),nnz(a.JPattern));
    for k=1:max(a.groups)
        ids=find(a.groups==k); up=z; down=z;
        up(ids)=z(ids)+h(ids); down(ids)=z(ids)-h(ids);
        delta=mdp.equations(0,up,a)-mdp.equations(0,down,a);
        for j=ids(:).'
            rows=find(a.JPattern(:,j));
            J(rows,j)=delta(rows)/(up(j)-down(j));
        end
    end
    g=a.algebraic; d=~g;
    K=full(a.M(d,d)\(J(d,d)-J(d,g)*(J(g,g)\J(g,d))));
    vals=eig(K);
    [~,ord]=sort(real(vals),'descend'); vals=vals(ord);
    % Check the origin of neutral modes, rather than inferring it from magnitude.
    angle=zeros(numel(z),1); bat=angle;
    for k=study.genIndices(:).', angle(a.index{k}(1))=1;end
    bat(a.index{study.siteIndex}(6))=1;
    neutral=abs(vals)<1e-5;
    electro=imag(vals)>2*pi*.1 & imag(vals)<2*pi*3;
    report=struct('initialResidual',norm(f,inf), ...
        'relativeJacobianRankCheck',rcond(full(J(g,g))), ...
        'differentialCount',sum(d),'algebraicCount',sum(g), ...
        'commonRotationResidual',norm(K*angle(d),inf), ...
        'idleBatteryResidual',norm(K*bat(d),inf), ...
        'nearZeroModes',vals(neutral), ...
        'rightmostNonNeutral',max(real(vals(~neutral))), ...
        'minDamping01to3Hz',min(-real(vals(electro))./abs(vals(electro))), ...
        'dominant01to3Hz',vals(find(electro,1)),'spectrum',vals);
end
