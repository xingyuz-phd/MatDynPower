function a = assemble(model)
%ASSEMBLE Stack local descriptor rows and the real/imaginary bus KCL rows.
% Device currents are positive INTO the network, on the common per-unit base.
    ids=model.busIDs(:); nb=numel(ids); ds=model.devices;
    if nb==0 || numel(unique(ids))~=nb || any(~isfinite(ids)) || ...
            ~isequal(size(model.Y),[nb nb]) || numel(model.V0)~=nb || ...
            any(~isfinite(nonzeros(model.Y))) || any(~isfinite(model.V0(:)))
        error('mdp:Network','Check bus identifiers, admittance matrix and voltage guess.');
    end
    if ~iscell(ds), error('mdp:Devices','model.devices must be a cell array.'); end
    ndev=numel(ds); a.index=cell(ndev,1); a.ports=cell(ndev,1);
    blocks=cell(ndev+1,1); initials=blocks; flags=blocks; names=cell(ndev,1); n=0;
    for k=1:ndev
        d=ds{k}; names{k}=char(d.name); x=d.x0(:); N=numel(x);
        g=d.alg(:); M=sparse(d.M);
        if ~islogical(g) || numel(g)~=N || ~isequal(size(M),[N N]) || ...
                ~isreal(M) || any(~isfinite(nonzeros(M))) || ...
                nnz(M(g,:)) || nnz(M(:,g)) || ~isreal(x) || any(~isfinite(x))
            error('mdp:DeviceMass','Invalid index-1 mass block or initial vector in %s.',names{k});
        end
        if any(~g) && rcond(full(M(~g,~g))) < eps
            error('mdp:DeviceMass','Singular differential mass block in %s.',names{k});
        end
        [ok,port]=ismember(d.bus(:),ids);
        if ~all(ok), error('mdp:Port','Unknown bus in %s.',names{k}); end
        if ~isfield(d,'evaluate') || ~isa(d.evaluate,'function_handle') || ~isfield(d,'context')
            error('mdp:Device','%s needs an evaluate callback and context.',names{k});
        end
        if isfield(d,'guards') && ~isempty(d.guards) && ...
                (~isfield(d,'transition') || isempty(d.transition))
            error('mdp:Guard','%s has guards without a transition callback.',names{k});
        end
        a.index{k}=(n+(1:N)).'; a.ports{k}=port; n=n+N;
        initials{k}=x; flags{k}=g; blocks{k}=M;
    end
    if numel(unique(names))~=ndev, error('mdp:Names','Duplicate device names.'); end
    a.vr=(n+(1:nb)).'; a.vi=a.vr+nb;
    blocks{end}=sparse(2*nb,2*nb); flags{end}=true(2*nb,1);
    initials{end}=[real(model.V0(:));imag(model.V0(:))];
    a.M=blkdiag(blocks{:}); a.z0=vertcat(initials{:}); a.algebraic=vertcat(flags{:});
    P=sparse(n+2*nb,n+2*nb);
    Y=spones(model.Y);
    P([a.vr;a.vi],[a.vr;a.vi])=[Y Y;Y Y];
    for k=1:ndev
        ports=a.ports{k}; touched=[a.index{k};a.vr(ports);a.vi(ports)];
        P(touched,touched)=1;
    end
    a.JPattern=spones(P); a.model=model; a.names=names;
    % Columns with disjoint equation supports share a finite-difference call.
    a.algPattern=a.JPattern(a.algebraic,a.algebraic);
    a.algGroups=colorColumns(a.algPattern);
    a.groups=colorColumns(a.JPattern);
end

function group=colorColumns(A)
    ncol=size(A,2); group=zeros(ncol,1); adj=spones(A.'*A);
    for j=1:ncol
        used=group(find(adj(:,j))); %#ok<FNDSB>
        c=1; while any(used==c), c=c+1; end
        group(j)=c;
    end
end
