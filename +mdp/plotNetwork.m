function [p,G] = plotNetwork(model,ax)
%PLOTNETWORK Inspect buses, named devices and circuits in a descriptor model.
% [p,G] = mdp.plotNetwork(model) opens the connectivity diagram. G.Edges
% lists circuit identifiers; G.Nodes lists external bus IDs and device names.
% Supply an axes as the second input to reuse a figure.
    ids = model.busIDs(:);
    nb = numel(ids);
    ds = model.devices(:);
    n = numel(ds);
    labels = [compose("%g",ids); strings(n,1)];
    kind = [repmat("bus",nb,1); repmat("device",n,1)];
    ends = zeros(0,2);
    edgeKind = strings(0,1);
    circuit = strings(0,1);

    if isfield(model,'topology')
        addCircuits(model.topology.branches,"line");
        addCircuits(model.topology.xfmrs,"transformer");
    else
        % Y contains only the net coupling for each bus pair.
        [i,j] = find(triu(spones(model.Y) | spones(model.Y.'),1));
        ends = [i j];
        edgeKind = repmat("aggregate",numel(i),1);
        circuit = strings(numel(i),1);
    end
    for k = 1:n
        d = ds{k};
        labels(nb+k) = string(d.name);
        if isfield(d,'kind'), kind(nb+k) = string(d.kind); end
        [found,port] = ismember(d.bus(:),ids);
        if ~all(found), error('mdp:Port','Unknown bus in %s.',d.name); end
        ends = [ends; [port,repmat(nb+k,numel(port),1)]]; %#ok<AGROW>
        edgeKind = [edgeKind; repmat("terminal",numel(port),1)]; %#ok<AGROW>
        circuit = [circuit; strings(numel(port),1)]; %#ok<AGROW>
    end

    busID = [ids;nan(n,1)];
    nodes = table(labels,kind,busID,'VariableNames',{'Label','Kind','BusID'});
    edges = table(ends,edgeKind,circuit,'VariableNames',{'EndNodes','Kind','CircuitID'});
    G = graph(edges,nodes);
    if nargin<2 || isempty(ax)
        fig = figure('Name','MatDynPower network','NumberTitle','off','Color','w');
        ax = axes('Parent',fig);
    end
    p = plot(ax,G,'Layout','force','NodeLabel',cellstr(G.Nodes.Label), ...
        'NodeColor',[0.22 0.30 0.38],'EdgeColor',[0.48 0.53 0.58]);
    for item = ["line","transformer"]
        ix = find(G.Edges.Kind==item);
        if isempty(ix), continue; end
        color = [0.27 0.39 0.47];
        if item=="transformer", color = [0.64 0.33 0.09]; end
        highlight(p,'Edges',ix,'EdgeColor',color,'LineWidth',1.6);
    end
    % Group parallel records once. Graph keeps their circuit identifiers
    % aligned with the edge table even when it sorts the endpoints.
    if numedges(G)>0
        [~,~,group] = unique(G.Edges.EndNodes,'rows');
        multiplicity = accumarray(group,1);
        labelsAt = find(multiplicity(group)>1 & G.Edges.CircuitID~="");
        if ~isempty(labelsAt), labeledge(p,labelsAt,G.Edges.CircuitID(labelsAt)); end
    end
    paint("generator",[0.05 0.48 0.33]);
    paint("dataCenter",[0.47 0.25 0.68]);
    if isfield(model,'events')
        for e = model.events(:).'
            if isfield(e,'action') && isfield(e.action,'type') && strcmp(e.action.type,'busShunt')
                k = find(ids==e.action.bus,1);
                if ~isempty(k)
                    highlight(p,k,'NodeColor',[0.75 0.20 0.15],'MarkerSize',8);
                end
            end
        end
    end
    title(ax,'Network connectivity');
    axis(ax,'off');

    function addCircuits(rows,type)
        if isempty(rows), return; end
        [ok1,i] = ismember([rows.i].',ids);
        [ok2,j] = ismember([rows.j].',ids);
        if ~all(ok1 & ok2), error('mdp:Topology','Unknown bus in %s records.',type); end
        ends = [ends; i j];
        edgeKind = [edgeKind; repmat(type,numel(rows),1)];
        circuit = [circuit; string({rows.id}).'];
    end

    function paint(type,color)
        ix = find(G.Nodes.Kind==type);
        if ~isempty(ix), highlight(p,ix,'NodeColor',color,'MarkerSize',7); end
    end
end
