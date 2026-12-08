function p = parameters(f0)
% Paper's balanced single-UPS aggregate, with PSU states on a per-phase base.
    p.wb = 2*pi*f0;
    p.paperMVA = 30*1.5;
    p.alpha = 10*0.05/1.5;
    p.C = [10; 1; 10*p.alpha; 2.5*p.alpha]; % AFE, VSI, PFC, buck
    p.Rafe = 0.003;
    p.Rvsi = 0.003;
    p.Rpfc = 0.003/p.alpha;
    p.vBat = 1;
    p.ramp = 0.5; % recovery of discharge current, pu/s
    w = 2*pi*[20;20;100;10;20]; % AFE, battery, VSI, PFC, buck controllers
    zeta = [0.707;1;1;1;1];
    c = p.C([1;1;2;3;4]);
    p.kp = 2*zeta.*w.*c/p.wb;
    p.ki = w.^2.*c/p.wb;
end
