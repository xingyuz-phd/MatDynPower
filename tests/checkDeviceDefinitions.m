function checkDeviceDefinitions()
% Verify each device's local equilibrium, network port, and descriptor mass.
% These tests prescribe terminal operating points independently of a network.
    checkMachines();
    checkDataCenter();
    fprintf('Device operating points, port powers and mass matrices passed.\n');
end

function checkMachines()
    sg=devices.synchronousMachine();
    net.sbase=100;
    net.gens=struct('i',{1,2},'mbase',{75,130});
    dyn.genrou=repmat([6 0.04 1 0.05 4 0.3 1.8 1.7 0.35 0.45 0.2 0.12 0 0],2,1);
    dyn.ieeet1=repmat([0.03 25 0.04 8 -8 1 0.8 0.04 1.2 0 2 0 3 0],2,1);
    dyn.ieeet1(2,1)=0; % algebraic voltage transducer
    dyn.isHygov=[true;false];
    dyn.hygov={[0.05 0.3 4 0.1 0.3 0.2 1.3 0 1 1.5 0.8 0.08];[]};
    dyn.tgov1={[];[0.05 0.4 1.3 0 0.5 1.2 0.2]};
    v=[1.04*exp(0.13i);0.98*exp(-0.22i)];
    desired=[0.55+0.18i;0.86-0.12i];     % injections on the network base
    busLoad=[0.06+0.02i;0.04+0.03i];
    [x,sys]=sg.initialize(net,dyn,v,desired-busLoad,real(busLoad),imag(busLoad),2*pi*60);
    for k=1:2
        d=devices.synchronousMachine(sprintf('Machine %d',k),k,x,sys,k);
        unit=struct('genrou',dyn.genrou(k,:),'ieeet1',dyn.ieeet1(k,:),'mbase',net.gens(k).mbase);
        if k==1, unit.hygov=dyn.hygov{k}; else, unit.tgov1=dyn.tgov1{k}; end
        base=struct('sbase',net.sbase,'f0',60);
        single=sg.fromOperatingPoint('Single machine',k,v(k),desired(k),unit,base);
        assert(norm(single.x0-d.x0,inf)<1e-12 && isequal(single.M,d.M));
        [f,i]=single.evaluate(0,single.x0,v(k),single.context);
        assert(norm(f,inf)<1e-10,'Machine initialization violates its local DAE.');
        assert(abs(v(k)*conj(i)-desired(k))<1e-11,'Machine complex power has incorrect sign or MVA base.');
        alg=false(16,1); alg(15:16)=true;
        if k==2, alg([7 13 14])=true; end
        assert(isequal(d.alg,alg));
        expected=[1;8;6;1;0.04;0.05;dyn.ieeet1(k,1);0.04;0.8;1.2;zeros(6,1)];
        if k==1
            expected(11:14)=[0.1;0.3*4;0.3;1];
            % A disturbed water column distinguishes the machine-base law
            % from one that rescales Tw by the machine/system MVA ratio.
            state = d.x0;
            state(14) = 1.01*state(13);     % q/g = 1.01
            rhs = d.evaluate(0,state,v(k),d.context);
            tw = unit.hygov(9);
            assert(abs(rhs(14)/d.M(14,14)-(1-1.01^2)/tw)<1e-12, ...
                'HYGOV water flow must use the machine-base DYR time constant.');
        else
            expected(11:12)=[0.4;1.2];
        end
        assert(norm(full(d.M)-diag(expected),inf)<1e-13,'Unexpected machine mass block.');
    end
end

function checkDataCenter()
    dc=devices.dataCenter(); p=dc.parameters(60);
    vm=1.043; v=vm*exp(-0.21i); u=0.63; base=100;
    w=struct('start',u,'base',u,'rampAt',1,'rampTime',0.3,'waveAt',Inf, ...
        'frequency',1,'duty',0.5,'amplitude',0);
    d=devices.dataCenter('UPS',17,dc.initial(p,vm,u),p,67.5,base,w);
    direct=dc.fromOperatingPoint('UPS',17,v,p,67.5,base,w);
    assert(norm(direct.x0-d.x0,inf)<1e-12 && isequal(direct.M,d.M));
    [f,i]=direct.evaluate(0,direct.x0,v,direct.context);
    assert(norm(f,inf)<1e-11,'Data-center initialization violates its local DAE.');
    assert(abs(base*v*conj(i)+43.128681534159)<1e-9,'Unexpected signed grid-port power.');
    mass=[ones(4,1)/(2*pi*60);ones(5,1);zeros(2,1)];
    assert(isequal(d.alg,[false(9,1);true(2,1)]));
    assert(norm(full(d.M)-diag(mass),inf)<1e-14,'Unexpected DC energy or algebraic mass.');
    perturbed=d.x0; perturbed(10)=perturbed(10)+0.02;
    [residual,current]=d.evaluate(0,perturbed,v,d.context);
    assert(abs(residual(10)+0.02)<1e-12 && abs(current-i+0.02*(67.5/base)*v/vm)<1e-12, ...
        'AFE algebraic current must enter both the constraint and the network injection.');
end
