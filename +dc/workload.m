function u = workload(t,w)
% Local PSU power command. Duty is the high-level fraction; mean stays at base.
    ramp = min(max((t-w.rampAt)/w.rampTime,0),1);
    u = w.start+(w.base-w.start)*ramp;
    tau = t-w.waveAt;
    if tau>=0.001
        low = cos(2*pi*w.frequency*tau)>cos(pi*(1-w.duty));
        u = u+2*w.amplitude*((1-w.duty)-double(low));
    end
end
