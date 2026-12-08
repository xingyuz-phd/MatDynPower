function net = readRaw(filename)
    fid = fopen(filename, 'r');
    if fid < 0
        error('Cannot open RAW file: %s', filename);
    end
    lines = {};
    while true
        row = fgetl(fid);
        if ~ischar(row), break; end
        lines{end+1} = strtrim(row);
    end
    fclose(fid);

    % System base & frequency
    sbase = 100.0;
    f0    = 60.0;
    for k = 1:numel(lines)
        if startsWith(lines{k}, '0,')
            head = strsplit(lines{k}, '/');
            toks = strsplit(head{1}, ',');
            sbase = str2double(toks{2});
            f0    = str2double(toks{6});
            break;
        end
    end

    % Extract sections
    sec = struct('BUS', {{}}, 'LOAD', {{}}, 'GEN', {{}}, 'BRANCH', {{}}, 'XFMR', {{}});
    cur = '';
    for k = 1:numel(lines)
        ln = lines{k};
        if contains(ln, 'BEGIN BUS DATA'),                cur = 'BUS';    continue;
        elseif contains(ln, 'BEGIN LOAD DATA'),           cur = 'LOAD';   continue;
        elseif contains(ln, 'BEGIN FIXED SHUNT DATA'),    cur = '';       continue;
        elseif contains(ln, 'BEGIN GENERATOR DATA'),      cur = 'GEN';    continue;
        elseif contains(ln, 'BEGIN BRANCH DATA'),         cur = 'BRANCH'; continue;
        elseif contains(ln, 'BEGIN SYSTEM SWITCHING'),    cur = '';       continue;
        elseif contains(ln, 'BEGIN TRANSFORMER DATA'),    cur = 'XFMR';   continue;
        elseif contains(ln, 'BEGIN AREA DATA'),           break;
        end
        if ~isempty(cur) && ~isempty(ln) && ~startsWith(ln, '@!') && ~startsWith(ln, '0 /')
            sec.(cur){end+1} = ln;
        end
    end

    % Buses
    buses = repmat(struct('i',0,'name','','basekv',0,'ide',1,'vm',1,'va',0), numel(sec.BUS), 1);
    for k = 1:numel(sec.BUS)
        p = strsplit(sec.BUS{k}, ',');
        buses(k).i      = str2double(p{1});
        buses(k).name   = strtrim(strrep(p{2}, '''', ''));
        buses(k).basekv = str2double(p{3});
        buses(k).ide    = str2double(p{4});
        buses(k).vm     = str2double(p{8});
        buses(k).va     = str2double(p{9});
    end

    % Loads
    loads = struct('i',{},'id',{},'pl',{},'ql',{});
    for k = 1:numel(sec.LOAD)
        p = strsplit(sec.LOAD{k}, ',');
        if str2double(p{3}) == 1
            loads(end+1).i = str2double(p{1}); %#ok<AGROW>
            loads(end).id = strtrim(strrep(p{2}, '''', ''));
            loads(end).pl  = str2double(p{6});
            loads(end).ql  = str2double(p{7});
        end
    end

    % Generators
    gens = repmat(struct('i',0,'id','','pg',0,'qg',0,'vs',1,'mbase',100,'zr',0,'zx',0), numel(sec.GEN), 1);
    inService = false(numel(sec.GEN),1);
    for k = 1:numel(sec.GEN)
        p = strsplit(sec.GEN{k}, ',');
        inService(k)  = str2double(p{15}) == 1;
        gens(k).i     = str2double(p{1});
        gens(k).id    = strtrim(strrep(p{2}, '''', ''));
        gens(k).pg    = str2double(p{3});
        gens(k).qg    = str2double(p{4});
        gens(k).vs    = str2double(p{7});
        gens(k).mbase = str2double(p{9});
        gens(k).zr    = str2double(p{10});
        gens(k).zx    = str2double(p{11});
    end
    gens = gens(inService);

    % Branches
    branches = struct('i',{},'j',{},'id',{},'r',{},'x',{},'b',{});
    for k = 1:numel(sec.BRANCH)
        p = strsplit(sec.BRANCH{k}, ',');
        if str2double(p{24}) == 1
            branches(end+1).i = str2double(p{1}); %#ok<AGROW>
            branches(end).j   = str2double(p{2});
            branches(end).id  = strtrim(strrep(p{3}, '''', ''));
            branches(end).r   = str2double(p{4});
            branches(end).x   = str2double(p{5});
            branches(end).b   = str2double(p{6});
        end
    end

    % 2-Winding Transformers (4 lines each)
    xfmrs = struct('i',{},'j',{},'id',{},'r',{},'x',{},'t1',{},'ang1',{},'t2',{});
    idx = 1;
    while idx + 3 <= numel(sec.XFMR)
        p1 = strsplit(sec.XFMR{idx}, ',');
        if str2double(p1{3}) ~= 0
            error('io:Transformer','Three-winding RAW transformers require an equivalent two-winding representation.');
        end
        p2 = strsplit(sec.XFMR{idx+1}, ',');
        p3 = strsplit(sec.XFMR{idx+2}, ',');
        p4 = strsplit(sec.XFMR{idx+3}, ',');
        idx = idx + 4;
        stat = str2double(p1{12});
        if stat == 1
            xfmrs(end+1).i  = str2double(p1{1}); %#ok<AGROW>
            xfmrs(end).j    = str2double(p1{2});
            xfmrs(end).id   = strtrim(strrep(p1{4}, '''', ''));
            xfmrs(end).r    = str2double(p2{1});
            xfmrs(end).x    = str2double(p2{2});
            xfmrs(end).t1   = str2double(p3{1});
            xfmrs(end).ang1 = str2double(p3{3});
            xfmrs(end).t2   = str2double(p4{1});
        end
    end

    net.sbase    = sbase;
    net.f0       = f0;
    net.buses    = buses;
    net.loads    = loads;
    net.gens     = gens;
    net.branches = branches;
    net.xfmrs    = xfmrs;
end
