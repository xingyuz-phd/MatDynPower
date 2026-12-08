function [mdl,model,times,study] = buildCase39Fault(filename)
%BUILDCASE39FAULT Build a short grid-fault study with the Bus 18 UPS online.
% [mdl,model,times,study] = buildCase39Fault('site_fault.slx');
% sim(mdl) and mdp.simulate(model,times) use the same initialized case.
    if nargin<1, filename='site_fault.slx'; end
    c = pnnl39.config('matched');
    c.site.relay = [];             % fixed online mode in both solvers
    c.site.modeSchedule = [];
    c.faultBus = 16;
    c.faultOhms = 0.1i;
    c.on = 0.10;
    c.off = 0.15;
    c.stop = 0.35;
    [model,study] = makeCase39(c);
    times = unique([(0:0.005:c.stop).';c.on;c.off;c.stop]);
    mdl = mdp.buildSimulink(model,times,filename);
end
