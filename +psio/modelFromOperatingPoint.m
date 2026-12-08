function model = modelFromOperatingPoint(net,Y,V0,x0,sys,skipLoad)
%MODELFROMOPERATINGPOINT Construct descriptor devices from solved RAW records.
% skipLoad is an optional index into net.loads for a case-specific replacement.
    if nargin<6, skipLoad=[]; end
    model.busIDs=net.busIDs;
    model.Y=sparse(Y);
    model.V0=V0;
    model.systemMVA=net.sbase;
    model.baseHz=net.f0;
    model.topology=net.topology;
    model.devices={};
    for k=1:sys.ng
        bus=net.busIDs(sys.genBus(k));
        name=sprintf('generator_%d',bus);
        d=devices.synchronousMachine(name,bus,x0(k,:).',sys,k);
        d.kind='generator';
        d.sourceId=net.gens(k).id;
        governor='TGOV1';
        if sys.isHygov(k), governor='HYGOV'; end
        d.modelNames={'GENROU','IEEET1',governor};
        model.devices{end+1}=d;
    end
    for k=1:numel(net.loads)
        if isequal(k,skipLoad), continue; end
        row=net.loads(k);
        bus=net.busIDs(row.i);
        y=complex(row.pl,-row.ql)/(net.sbase*abs(V0(row.i))^2);
        d=devices.admittance(sprintf('load_%d_%s',bus,row.id),bus,y);
        d.kind='load';
        d.sourceId=row.id;
        model.devices{end+1}=d;
    end
    model.events=struct('time',{},'name',{},'action',{});
end
