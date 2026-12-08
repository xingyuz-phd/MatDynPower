function [z,slope,resnorm] = consistent(t,z,a)
%CONSISTENT Solve only algebraic rows; preserve differential states and resets.
    g=a.algebraic; d=~g; tol=3e-10; f=mdp.equations(t,z,a);
    for iter=1:18
        base=f(g); err=norm(base,inf);
        if err<=tol, break; end
        if ~isfinite(err), error('mdp:Consistency','Nonfinite algebraic residual at t=%.12g.',t); end
        J=algebraicJacobian(t,z,a,base);
        delta=-(J\base);
        old=z(g); scale=1;
        while scale>=1/256
            z(g)=old+scale*delta; trial=mdp.equations(t,z,a);
            if norm(trial(g),inf)<err, break; end
            scale=scale/2;
        end
        if scale<1/256
            error('mdp:Consistency','Algebraic Newton failed at t=%.12g (residual %.3g). Check network reference and operating point.',t,err);
        end
        f=trial;
    end
    if norm(f(g),inf)>tol || any(~isfinite(f))
        error('mdp:Consistency','Inconsistent descriptor state at t=%.12g.',t);
    end
    if nargout>1
        slope=zeros(size(z));
        if any(d), slope(d)=a.M(d,d)\f(d); end
        % Differentiate 0=g(t,xd,xa) in the differential-state direction.
        h=sqrt(eps)*(1+abs(t))/max(1,norm(slope,inf));
        h=max(h,8*eps(max(1,abs(t))));
        next=mdp.equations(t+h,z+h*slope,a);
        directional=(next(g)-f(g))/h;
        if any(directional)
            J=algebraicJacobian(t,z,a,f(g));
            slope(g)=-(J\directional);
        end
        resnorm=norm(a.M*slope-f,inf);
    end
end

function J=algebraicJacobian(t,z,a,base)
    idx=find(a.algebraic); n=numel(idx); J=spalloc(n,n,nnz(a.algPattern));
    h=sqrt(eps)*(1+abs(z(idx)));
    for c=1:max(a.algGroups)
        cols=find(a.algGroups==c); zp=z;
        zp(idx(cols))=zp(idx(cols))+h(cols);
        val=mdp.equations(t,zp,a); diff=val(idx)-base;
        for j=cols.'
            rows=find(a.algPattern(:,j)); J(rows,j)=diff(rows)/h(j);
        end
    end
end
