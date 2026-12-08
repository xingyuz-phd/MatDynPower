function result = runTwoBus(showPlot)
%RUNTWOBUS Run the generic descriptor solver on a two-bus feeder.
% From the repository root: addpath('examples/twoBus'); r = runTwoBus(false);
    if nargin < 1, showPlot = true; end
    [model,p] = makeTwoBus();
    times = (0:0.005:0.8).';
    result = mdp.simulate(model,times,struct('RelTol',1e-7,'AbsTol',1e-9));
    if showPlot
        figure('Name','Two-bus descriptor simulation','Color','w');
        tiledlayout(2,1);
        nexttile;
        plot(result.t,abs(result.V(:,result.busIDs==p.loadBus)));
        ylabel('Load-bus voltage (pu)'); grid on
        nexttile;
        plot(result.t,result.devices{3}.x(:,1));
        xlabel('Time (s)'); ylabel('Load conductance (pu)'); grid on
    end
end
