function [p,q] = staticLoads(net)
% Positive demand on the system MVA base, indexed by internal bus row.
    n = numel(net.buses);
    p = accumarray([net.loads.i].',[net.loads.pl].'/net.sbase,[n,1]);
    q = accumarray([net.loads.i].',[net.loads.ql].'/net.sbase,[n,1]);
end
