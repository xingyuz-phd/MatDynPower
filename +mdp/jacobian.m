function J = jacobian(t,z,a,algebraicOnly,base)
%JACOBIAN Sparse derivative of the assembled RHS (or of its algebraic block).
% Simultaneous columns have disjoint row supports. Use a finite perturbation
% even at zero states, e.g. at synchronous speed or a zero bus-angle reference.
    if nargin<4, algebraicOnly=false; end
    if algebraicOnly
        idx=find(a.algebraic); pattern=a.algPattern; groups=a.algGroups;
    else
        idx=(1:numel(z)).'; pattern=a.JPattern; groups=a.groups;
    end
    if nargin<5
        f=mdp.equations(t,z,a); base=f(idx);
    end
    J=spalloc(numel(idx),numel(idx),nnz(pattern));
    h=sqrt(eps)*(1+abs(z(idx)));
    for c=1:max(groups)
        cols=find(groups==c); zp=z; zp(idx(cols))=zp(idx(cols))+h(cols);
        actual=zp(idx(cols))-z(idx(cols));
        f=mdp.equations(t,zp,a); delta=f(idx)-base;
        for k=1:numel(cols)
            j=cols(k); rows=find(pattern(:,j)); J(rows,j)=delta(rows)/actual(k);
        end
    end
end
