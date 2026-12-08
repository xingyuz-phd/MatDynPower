function dyn = readDyr(filename, gens)
    fid = fopen(filename, 'r');
    if fid < 0
        error('Cannot open DYR file: %s', filename);
    end
    genBuses = [gens.i];
    hasIds = isfield(gens,'id');
    if hasIds, genIds = {gens.id}; end
    ng = numel(gens);

    dyn.genrou  = zeros(ng, 14);
    dyn.ieeet1  = zeros(ng, 14);
    dyn.isHygov = false(ng, 1);
    dyn.hygov   = cell(ng, 1);
    dyn.tgov1   = cell(ng, 1);

    while true
        row = fgetl(fid);
        if ~ischar(row), break; end
        ln = strtrim(row);
        if isempty(ln) || startsWith(ln, '//')
            continue;
        end
        body = strsplit(ln, '/');
        toks = strsplit(strtrim(body{1}), ',');
        bus  = str2double(toks{1});
        mdl  = strtrim(strrep(toks{2}, '''', ''));
        vals = zeros(1, numel(toks) - 3);
        for m = 4:numel(toks)
            vals(m - 3) = str2double(toks{m});
        end
        matches = genBuses == bus;
        if hasIds
            unitId = strtrim(strrep(toks{3}, '''', ''));
            matches = matches & strcmp(genIds,unitId);
        end
        gIdx = find(matches, 1);
        if isempty(gIdx), continue; end

        switch mdl
            case 'GENROU'
                dyn.genrou(gIdx, :) = vals(1:14);
            case 'IEEET1'
                dyn.ieeet1(gIdx, :) = vals(1:14);
            case 'HYGOV'
                dyn.isHygov(gIdx) = true;
                dyn.hygov{gIdx}   = vals(1:12);
            case 'TGOV1'
                dyn.isHygov(gIdx) = false;
                dyn.tgov1{gIdx}   = vals(1:7);
        end
    end
    fclose(fid);
end
