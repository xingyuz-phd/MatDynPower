function [net,dyn] = readCase(raw,dyr)
% Preserve external bus numbers for output; all solver arrays use row indices.
    net = psio.readRaw(raw);
    dyn = psio.readDyr(dyr,net.gens);
    net.busIDs = [net.buses.i].';
    if numel(unique(net.busIDs))~=numel(net.busIDs)
        error('io:BusID','Duplicate bus number.');
    end
    if numel(unique([net.gens.i]))~=numel(net.gens)
        error('io:GeneratorID','This DYR reader supports one generator per bus.');
    end
    % The diagram uses equipment identities and external bus numbers. Keep
    % those records before mapping the numerical network to matrix rows.
    net.topology = struct('buses',net.buses,'branches',net.branches,'xfmrs',net.xfmrs);
    families = {'loads','gens','branches','xfmrs'};
    for k=1:numel(families)
        key = families{k}; rows = net.(key);
        for n=1:numel(rows)
            rows(n).i = busRow(net.busIDs,rows(n).i);
            if isfield(rows,'j'), rows(n).j = busRow(net.busIDs,rows(n).j); end
        end
        net.(key) = rows;
    end
    if any(dyn.genrou(:,5)<=0) || any(dyn.ieeet1(:,3)<=0) || ...
            any(cellfun(@isempty,dyn.hygov) & cellfun(@isempty,dyn.tgov1))
        error('io:DYR','Missing or unsupported generator, exciter or governor record.');
    end
end

function i=busRow(ids,id)
    i=find(ids==id);
    if numel(i)~=1, error('io:BusID','Unresolved bus %g.',id); end
end
