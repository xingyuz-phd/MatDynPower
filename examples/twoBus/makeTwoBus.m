function [model,p] = makeTwoBus()
%MAKETWOBUS Source, series feeder, recovering load and switched shunt.
% Bus voltages and currents are positive-sequence phasors, in per unit.
% The algebraic load-current variables couple directly to the network KCL.
    p.sourceBus = 101;
    p.loadBus = 37;
    p.sourceVoltage = 1.02*exp(1i*0.08);
    p.sourceZ = 0.02+0.08i;
    p.lineZ = 0.03+0.12i;
    p.gInitial = 0.4;
    p.gFinal = 0.8;
    p.tau = 0.12;
    p.shunt = 0.25;
    p.demandTime = 0.15;
    p.shuntTime = 0.4;
    model.busIDs = [p.sourceBus; p.loadBus];
    model.Y = sparse(2,2); % The two-port device provides the line admittance.

    vLoad = p.sourceVoltage/(1+(p.sourceZ+p.lineZ)*p.gInitial);
    iLoad = p.gInitial*vLoad;
    model.V0 = [vLoad+p.lineZ*iLoad; vLoad];

    supply = devices.voltageSource('Source',p.sourceBus,p.sourceVoltage,p.sourceZ);
    feeder = devices.branch('Feeder',p.sourceBus,p.loadBus,p.lineZ,0,1);
    loadDevice.name = 'Recovering conductance';
    loadDevice.bus = p.loadBus;
    loadDevice.x0 = [p.gInitial; real(iLoad); imag(iLoad)];
    loadDevice.M = diag([p.tau,0,0]);
    loadDevice.alg = [false;true;true];
    loadDevice.context = struct('demand',p.gInitial);
    loadDevice.evaluate = @loadEquations;
    shunt = devices.admittance('Shunt',p.loadBus,0);
    model.devices = {supply,feeder,loadDevice,shunt};

    model.events(1) = struct('time',p.demandTime,'name','Demand increase', ...
        'apply',@(t,m,x) setDemand(t,m,x,p.gFinal));
    model.events(2) = struct('time',p.shuntTime,'name','Close shunt', ...
        'apply',@(t,m,x) closeShunt(t,m,x,p.loadBus,p.shunt));
end

function [f,injection] = loadEquations(~,x,v,c)
    conductance = x(1);
    current = complex(x(2),x(3)); % positive into the load
    mismatch = conductance*v(1)-current;
    f = [c.demand-conductance; real(mismatch); imag(mismatch)];
    injection = -current;         % device current is positive into the network
end

function [m,x] = setDemand(~,m,x,newDemand)
    names = cellfun(@(d) d.name,m.devices,'UniformOutput',false);
    k = find(strcmp(names,'Recovering conductance'),1);
    m.devices{k}.context.demand = newDemand;
end

function [m,x] = closeShunt(~,m,x,bus,g)
    names = cellfun(@(d) d.name,m.devices,'UniformOutput',false);
    k = find(strcmp(names,'Shunt'),1);
    m.devices{k} = devices.admittance('Shunt',bus,g);
end
