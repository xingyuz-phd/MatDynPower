function checkDescriptor()
%CHECKDESCRIPTOR Analytic regressions for generic descriptor assembly and solution.
% Run from the repository root with addpath('tests','examples/twoBus').
    feederCheck();
    mutualInductanceCheck();
    guardCheck();
    fprintf('Generic descriptor regressions passed.\n');
end

function feederCheck()
    [m,p] = makeTwoBus();
    t = unique([(0:0.01:0.8).';p.demandTime;p.shuntTime-1e-5;p.shuntTime]);
    % Close the model at equilibrium and check the descriptor residual directly.
    a = mdp.assemble(m);
    r0 = mdp.residual(0,a.z0,zeros(size(a.z0)),a);
    small(r0,2e-11,'initial assembled residual');
    small(full(a.M(a.index{3},a.index{3}))-diag([p.tau,0,0]),0,'local mass block');
    assert(nnz(a.algebraic)==6,'Expected two local and four network algebraic variables.');

    % Perturb only algebraic guesses. The initialization must recover the
    % consistent voltage and current while retaining the initial conductance.
    m.V0 = m.V0.*[0.97+0.02i;1.03-0.01i];
    m.devices{3}.x0(2:3) = m.devices{3}.x0(2:3) + [0.02;-0.01];
    opt = struct('RelTol',1e-8,'AbsTol',1e-10,'MaxStep',0.02);
    s = mdp.simulate(m,t,opt);
    small(s.t-t,1e-12,'requested times');
    assert(isequal(s.busIDs(:),[101;37]),'External bus order changed.');

    g = p.gInitial*ones(size(t));
    after = t>=p.demandTime;
    g(after) = p.gFinal+(p.gInitial-p.gFinal)*exp(-(t(after)-p.demandTime)/p.tau);
    gShunt = p.shunt*(t>=p.shuntTime);
    vLoad = p.sourceVoltage./(1+(p.sourceZ+p.lineZ)*(g+gShunt));
    iSource = (g+gShunt).*vLoad;
    expectedV = [vLoad+p.lineZ*iSource,vLoad];
    small(s.devices{3}.x(:,1)-g,2e-6,'load conductance');
    small(s.V-expectedV,2e-6,'two-bus voltage');
    small(s.devices{1}.current-iSource,3e-6,'source injection');
    small(s.devices{2}.current-[-iSource,iSource],3e-6,'two-port feeder injections');
    small(s.devices{3}.current+g.*vLoad,3e-6,'load injection');
    small(complex(s.devices{3}.x(:,2),s.devices{3}.x(:,3))-g.*vLoad,3e-6, ...
        'local algebraic current');
    small(s.devices{4}.current+gShunt.*vLoad,3e-6,'shunt injection');
    small(s.devices{1}.current+s.devices{2}.current(:,1),1e-6,'source-bus KCL');
    small(s.devices{2}.current(:,2)+s.devices{3}.current+s.devices{4}.current,1e-6,'load-bus KCL');
    j=find(t==p.shuntTime,1);
    assert(abs(s.V(j,2)-s.V(j-1,2))>1e-3,'Missing instantaneous shunt response.');

    % Device ordering and numerical bus IDs do not affect the physics.
    m.devices=m.devices([4,3,1,2]);
    m.busIDs=flipud(m.busIDs); m.V0=flipud(m.V0); m.Y=m.Y([2,1],[2,1]);
    b=mdp.simulate(m,t,opt);
    small(b.V(:,[2,1])-s.V,2e-6,'invariance under assembly order');
end

function mutualInductanceCheck()
    % Resistance-fed coupled windings. The second winding is shorted through R2.
    % Eliminating terminal voltage gives L*di/dt=[E;0]-Rtotal*i.
    sourceEMF=1.05; sourceR=0.25; windingR=[0.40;0.55];
    L=[0.3,0.08;0.08,0.2];
    m.busIDs=47; m.Y=sparse(1,1); m.V0=sourceEMF;
    d=struct('name','Coupled windings','bus',47,'x0',[0;0],'M',L, ...
        'alg',[false;false],'context',windingR,'evaluate',@windingEquations);
    m.devices={devices.voltageSource('Supply',47,sourceEMF,sourceR),d};
    m.events=struct('time',{},'name',{},'apply',{});
    t=(0:0.05:0.6).';
    s=mdp.simulate(m,t,struct('RelTol',1e-8,'AbsTol',1e-10,'MaxStep',0.03));
    totalR=diag(windingR+[sourceR;0]);
    steady=totalR\[sourceEMF;0];
    A=-(L\totalR);
    expected=zeros(numel(t),2);
    for k=1:numel(t)
        expected(k,:)=(steady-expm(A*t(k))*steady).';
    end
    small(s.devices{2}.x-expected,2e-6,'mutually coupled inductor currents');
    small(s.V-(sourceEMF-sourceR*expected(:,1)),2e-6,'winding terminal voltage');
end

function [f,i] = windingEquations(~,x,v,windingR)
    f=[real(v(1));0]-windingR.*x;
    i=-x(1);
end

function guardCheck()
    % Charge a scalar state up to a threshold, then latch and discharge.
    d=struct('name','Relay','bus',12,'x0',0,'M',1,'alg',false, ...
        'context',struct('latched',false),'evaluate',@latchEquations, ...
        'guards',@latchGuard,'transition',@latchTransition);
    m.busIDs=12; m.V0=1; m.Y=sparse(1,1);
    m.devices={devices.voltageSource('Supply',12,1,0.05),d};
    m.events=struct('time',{},'name',{},'apply',{});
    t=[0;0.12;0.249;0.251;0.4];
    s=mdp.simulate(m,t,struct('RelTol',1e-8,'AbsTol',1e-10,'MaxStep',0.02));
    expected=min(t,0.25)-max(0,t-0.25);
    small(s.devices{2}.x-expected,1e-6,'event-located relay transition');
    active=t>0.25;
    small(s.V-(1-0.005*active),1e-7,'relay current switching');
    assert(size(s.eventLog,1)==1,'Expected a single relay transition.');
end

function [f,i]=latchEquations(~,~,~,c)
    f=1-2*double(c.latched); i=-0.1*double(c.latched);
end
function [value,dir]=latchGuard(~,x,~,c)
    if c.latched, value=1; else, value=x-0.25; end
    dir=1;
end
function [x,c]=latchTransition(~,~,x,~,c)
    c.latched=true;
end
function small(x,tolerance,quantity)
    err=max(abs(x(:)));
    assert(~isempty(err) && isfinite(err) && err<=tolerance, ...
        'Descriptor check failed for %s, maximum absolute error %.12g.',quantity,err);
end
