function model = importCase(rawFile,dyrFile)
%IMPORTCASE Build a positive-sequence descriptor model from PSS/E RAW and DYR.
% Uses the RAW/DYR subset supported by psio.readCase. Machines are initialized
% from the solved power flow. Each in-service RAW load becomes an admittance
% drawing its specified complex power at the solved voltage.
    [net,dyn]=psio.readCase(rawFile,dyrFile);
    Y=psnet.admittance(numel(net.busIDs),net.branches,net.xfmrs);
    [V0,S0]=psnet.powerFlow(net,Y);
    [pLoad,qLoad]=psnet.staticLoads(net);
    machine=devices.synchronousMachine();
    [x0,sys]=machine.initialize(net,dyn,V0,S0,pLoad,qLoad,2*pi*net.f0);
    model=psio.modelFromOperatingPoint(net,Y,V0,x0,sys);
end
