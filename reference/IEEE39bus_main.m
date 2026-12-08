%% IEEE 39-Bus Dynamic Simulation in Pure MATLAB (Aligned with PSS/E v34/v35)
% =========================================================================
% Matches PSS/E power flow (FNSL) and dynamic simulation (CONG + CONL +
% GENROU + IEEET1 + HYGOV + TGOV1) using Modified Euler (Predictor-Corrector)
% integration with DELT = 0.004166 s (1/4 cycle at 60 Hz).
%
% Place this script in the same directory as:
%   - IEEE39bus_original_Modified_v34.raw
%   - IEEE39bus_original_Modified5_only_TGOV1.dyr
%
% Supported disturbances (matching Disturbance.py):
%   eventType = 0 : Bus 16 three-phase fault (Z_f = 0 + j*0.1 Ohm) at 5.0-5.1 s
%   eventType = 1 : Generator 32 ('1') trip at t = 5.0 s
% =========================================================================
clear; clc; close all;

%% 1. Simulation Configuration (Matches Disturbance.py)
rawFile        = 'IEEE39bus_original_Modified_v34.raw';
dyrFile        = 'IEEE39bus_original_Modified5_only_TGOV1.dyr';

eventType      = 1;        % 0 -> Bus 16 fault, 1 -> Gen 32 trip
eventStartTime = 5.0;      % s
eventEndTime   = 5.1;      % s (fault clearing time for eventType = 0)
simEndTime     = 50.0;     % s
dt             = 0.004166; % s (PSS/E DELT = 1/4 cycle at 60 Hz)
recStride      = 4;        % record every 4 steps (~16.664 ms = 1 cycle)

faultBusNum    = 16;       % Fault bus for eventType = 0
faultZ_ohm     = 0.0 + 1j * 0.1; % PSS/E dist_bus_fault(..., units=3, basekv=0, [0.0, 0.1]) -> Ohms
tripGenBusNum  = 32;       % Tripped generator bus for eventType = 1

%% 2. Parse .raw and .dyr Files
fprintf('Parsing %s and %s ...\n', rawFile, dyrFile);
net = parse_psse_raw(rawFile);
dyn = parse_psse_dyr(dyrFile, net.gens);

nb    = numel(net.buses);
ng    = numel(net.gens);
sbase = net.sbase;
f0    = net.f0;
w0    = 2 * pi * f0;

%% 3. Build Y-Bus and Solve Power Flow (Newton-Raphson)
Y0 = build_ybus(nb, net.branches, net.xfmrs);
[V0, S0, pfIter] = solve_power_flow(net, Y0);

% Verify power flow against .raw values
vm_raw = [net.buses.vm].';
va_raw = [net.buses.va].';
fprintf('Power Flow converged in %d iterations.\n', pfIter);
fprintf('  Max |dVm| vs .raw : %.6f pu\n', max(abs(abs(V0) - vm_raw)));
fprintf('  Max |dVa| vs .raw : %.4f deg\n', max(abs(rad2deg(angle(V0)) - va_raw)));

%% 4. Constant-Impedance Load Conversion (PSS/E CONL [0, 100, 0, 100])
Ydyn  = Y0;
pLoad = zeros(nb, 1);
qLoad = zeros(nb, 1);
for k = 1:numel(net.loads)
    bi = net.loads(k).i;
    pLoad(bi) = pLoad(bi) + net.loads(k).pl / sbase;
    qLoad(bi) = qLoad(bi) + net.loads(k).ql / sbase;
end
for k = 1:nb
    if pLoad(k) ~= 0 || qLoad(k) ~= 0
        Ydyn(k, k) = Ydyn(k, k) + (pLoad(k) - 1j * qLoad(k)) / (abs(V0(k))^2);
    end
end

%% 5. Dynamic Model Initialization (GENROU + IEEET1 + HYGOV/TGOV1)
[x0, sys] = init_dynamic_models(net, dyn, V0, S0, pLoad, qLoad, w0);

% Verify flat-start initialization (dx0 should be ~0)
genOn = true(ng, 1);
luFac = factor_network(Ydyn, sys, genOn, 0, 0);
[Vcheck, Epp_d, Epp_q] = solve_network(x0, luFac, sys, genOn, nb);
[dx0, ~, ~] = eval_rhs(x0, Vcheck, Epp_d, Epp_q, sys, genOn);
fprintf('Flat-start check: max|dx(0)| = %.3e, max|V(0)-V0| = %.3e\n', ...
    max(abs(dx0(:))), max(abs(Vcheck - V0)));

%% 6. Time-Domain Simulation (Modified Euler / Predictor-Corrector)
nSteps = round(simEndTime / dt);
nRec   = floor(nSteps / recStride) + 2;

tRec   = zeros(nRec, 1);
VbusRec = zeros(nRec, nb);
EtermRec = zeros(nRec, ng);
fRec   = zeros(nRec, ng);
PRec   = zeros(nRec, ng);
QRec   = zeros(nRec, ng);

% Convert fault impedance from Ohms to pu on system MVA & bus kV base
faultBaseKV = net.buses(faultBusNum).basekv;
zBaseFault  = (faultBaseKV^2) / sbase;
faultZ_pu   = faultZ_ohm / zBaseFault;
tripGenIdx  = find(sys.genBus == tripGenBusNum, 1);

x = x0;
t = 0.0;
rIdx = 0;
faultActive = false;
tripped     = false;

fprintf('Running time-domain simulation (eventType = %d, T = %.1f s, dt = %.6f s)...\n', ...
    eventType, simEndTime, dt);
tic;

for step = 0:nSteps
    % --- Handle Discrete Events ---
    if eventType == 1 && ~tripped && t >= eventStartTime - 1e-9
        genOn(tripGenIdx) = false;
        tripped = true;
        luFac = factor_network(Ydyn, sys, genOn, 0, 0);
    elseif eventType == 0
        if ~faultActive && t >= eventStartTime - 1e-9 && t < eventEndTime - 1e-9
            faultActive = true;
            luFac = factor_network(Ydyn, sys, genOn, faultBusNum, faultZ_pu);
        elseif faultActive && t >= eventEndTime - 1e-9
            faultActive = false;
            luFac = factor_network(Ydyn, sys, genOn, 0, 0);
        end
    end

    % --- Network Solution & State Derivatives ---
    [V, Epp_d, Epp_q] = solve_network(x, luFac, sys, genOn, nb);
    [dx1, Pe_mw, Qe_mvar] = eval_rhs(x, V, Epp_d, Epp_q, sys, genOn);

    % --- Record Channels ---
    if mod(step, recStride) == 0
        rIdx = rIdx + 1;
        tRec(rIdx)        = t;
        VbusRec(rIdx, :)  = abs(V).';
        eterm             = abs(V(sys.genBus)).';
        eterm(~genOn.')   = 0.0; % Matches PSS/E ETERM channel behavior when tripped
        EtermRec(rIdx, :) = eterm;
        fRec(rIdx, :)     = f0 * (1.0 + x(:, 2)).';
        PRec(rIdx, :)     = Pe_mw.';
        QRec(rIdx, :)     = Qe_mvar.';
    end

    if step == nSteps
        break;
    end

    % --- Predictor Step ---
    xPred = clamp_states(x + dt * dx1, V, sys, genOn);
    [Vp, Epp_dp, Epp_qp] = solve_network(xPred, luFac, sys, genOn, nb);
    [dx2, ~, ~] = eval_rhs(xPred, Vp, Epp_dp, Epp_qp, sys, genOn);

    % --- Corrector Step (Modified Euler) ---
    x = clamp_states(x + 0.5 * dt * (dx1 + dx2), Vp, sys, genOn);
    t = t + dt;
end

elapsed = toc;
tRec     = tRec(1:rIdx);
VbusRec  = VbusRec(1:rIdx, :);
EtermRec = EtermRec(1:rIdx, :);
fRec     = fRec(1:rIdx, :);
PRec     = PRec(1:rIdx, :);
QRec     = QRec(1:rIdx, :);

fprintf('Simulation completed in %.2f s (%d steps).\n', elapsed, nSteps);

%% 7. Plot Results (Matching Reference Figures)
plot_results(tRec, EtermRec, fRec, PRec, QRec, sys.genBus, eventType);

%% ========================================================================
%  LOCAL FUNCTIONS
%  ========================================================================

function net = parse_psse_raw(filename)
    fid = fopen(filename, 'r');
    if fid < 0
        error('Cannot open RAW file: %s', filename);
    end
    lines = {};
    while ~feof(fid)
        lines{end+1} = strtrim(fgetl(fid)); %#ok<AGROW>
    end
    fclose(fid);

    % System base & frequency
    sbase = 100.0;
    f0    = 60.0;
    for k = 1:numel(lines)
        if startsWith(lines{k}, '0,')
            head = strsplit(lines{k}, '/');
            toks = strsplit(head{1}, ',');
            sbase = str2double(toks{2});
            f0    = str2double(toks{6});
            break;
        end
    end

    % Extract sections
    sec = struct('BUS', {{}}, 'LOAD', {{}}, 'GEN', {{}}, 'BRANCH', {{}}, 'XFMR', {{}});
    cur = '';
    for k = 1:numel(lines)
        ln = lines{k};
        if contains(ln, 'BEGIN BUS DATA'),                cur = 'BUS';    continue;
        elseif contains(ln, 'BEGIN LOAD DATA'),           cur = 'LOAD';   continue;
        elseif contains(ln, 'BEGIN FIXED SHUNT DATA'),    cur = '';       continue;
        elseif contains(ln, 'BEGIN GENERATOR DATA'),      cur = 'GEN';    continue;
        elseif contains(ln, 'BEGIN BRANCH DATA'),         cur = 'BRANCH'; continue;
        elseif contains(ln, 'BEGIN SYSTEM SWITCHING'),    cur = '';       continue;
        elseif contains(ln, 'BEGIN TRANSFORMER DATA'),    cur = 'XFMR';   continue;
        elseif contains(ln, 'BEGIN AREA DATA'),           break;
        end
        if ~isempty(cur) && ~isempty(ln) && ~startsWith(ln, '@!') && ~startsWith(ln, '0 /')
            sec.(cur){end+1} = ln;
        end
    end

    % Buses
    buses = repmat(struct('i',0,'basekv',0,'ide',1,'vm',1,'va',0), numel(sec.BUS), 1);
    for k = 1:numel(sec.BUS)
        p = strsplit(sec.BUS{k}, ',');
        buses(k).i      = str2double(p{1});
        buses(k).basekv = str2double(p{3});
        buses(k).ide    = str2double(p{4});
        buses(k).vm     = str2double(p{8});
        buses(k).va     = str2double(p{9});
    end

    % Loads
    loads = struct('i',{},'pl',{},'ql',{});
    for k = 1:numel(sec.LOAD)
        p = strsplit(sec.LOAD{k}, ',');
        if str2double(p{3}) == 1
            loads(end+1).i = str2double(p{1}); %#ok<AGROW>
            loads(end).pl  = str2double(p{6});
            loads(end).ql  = str2double(p{7});
        end
    end

    % Generators
    gens = repmat(struct('i',0,'pg',0,'qg',0,'vs',1,'mbase',100,'zr',0,'zx',0), numel(sec.GEN), 1);
    for k = 1:numel(sec.GEN)
        p = strsplit(sec.GEN{k}, ',');
        gens(k).i     = str2double(p{1});
        gens(k).pg    = str2double(p{3});
        gens(k).qg    = str2double(p{4});
        gens(k).vs    = str2double(p{7});
        gens(k).mbase = str2double(p{9});
        gens(k).zr    = str2double(p{10});
        gens(k).zx    = str2double(p{11});
    end

    % Branches
    branches = struct('i',{},'j',{},'r',{},'x',{},'b',{});
    for k = 1:numel(sec.BRANCH)
        p = strsplit(sec.BRANCH{k}, ',');
        if str2double(p{24}) == 1
            branches(end+1).i = str2double(p{1}); %#ok<AGROW>
            branches(end).j   = str2double(p{2});
            branches(end).r   = str2double(p{4});
            branches(end).x   = str2double(p{5});
            branches(end).b   = str2double(p{6});
        end
    end

    % 2-Winding Transformers (4 lines each)
    xfmrs = struct('i',{},'j',{},'r',{},'x',{},'t1',{},'ang1',{},'t2',{});
    idx = 1;
    while idx + 3 <= numel(sec.XFMR)
        p1 = strsplit(sec.XFMR{idx}, ',');
        p2 = strsplit(sec.XFMR{idx+1}, ',');
        p3 = strsplit(sec.XFMR{idx+2}, ',');
        p4 = strsplit(sec.XFMR{idx+3}, ',');
        idx = idx + 4;
        stat = str2double(p1{12});
        busK = str2double(p1{3});
        if stat == 1 && busK == 0
            xfmrs(end+1).i  = str2double(p1{1}); %#ok<AGROW>
            xfmrs(end).j    = str2double(p1{2});
            xfmrs(end).r    = str2double(p2{1});
            xfmrs(end).x    = str2double(p2{2});
            xfmrs(end).t1   = str2double(p3{1});
            xfmrs(end).ang1 = str2double(p3{3});
            xfmrs(end).t2   = str2double(p4{1});
        end
    end

    net.sbase    = sbase;
    net.f0       = f0;
    net.buses    = buses;
    net.loads    = loads;
    net.gens     = gens;
    net.branches = branches;
    net.xfmrs    = xfmrs;
end

function dyn = parse_psse_dyr(filename, gens)
    fid = fopen(filename, 'r');
    if fid < 0
        error('Cannot open DYR file: %s', filename);
    end
    genBuses = [gens.i];
    ng = numel(gens);

    dyn.genrou  = zeros(ng, 14);
    dyn.ieeet1  = zeros(ng, 14);
    dyn.isHygov = false(ng, 1);
    dyn.hygov   = cell(ng, 1);
    dyn.tgov1   = cell(ng, 1);

    while ~feof(fid)
        ln = strtrim(fgetl(fid));
        if isempty(ln) || startsWith(ln, '//')
            continue;
        end
        body = strsplit(ln, '/');
        toks = strsplit(strtrim(body{1}), ',');
        bus  = str2double(toks{1});
        mdl  = strtrim(strrep(toks{2}, '''', ''));
        vals = zeros(1, numel(toks) - 3);
        for m = 4:numel(toks)
            vals(m - 3) = str2double(toks{m});
        end
        gIdx = find(genBuses == bus, 1);
        if isempty(gIdx), continue; end

        switch mdl
            case 'GENROU'
                dyn.genrou(gIdx, :) = vals(1:14);
            case 'IEEET1'
                dyn.ieeet1(gIdx, :) = vals(1:14);
            case 'HYGOV'
                dyn.isHygov(gIdx) = true;
                dyn.hygov{gIdx}   = vals(1:12);
            case 'TGOV1'
                dyn.isHygov(gIdx) = false;
                dyn.tgov1{gIdx}   = vals(1:7);
        end
    end
    fclose(fid);
end

function Y = build_ybus(nb, branches, xfmrs)
    Y = zeros(nb, nb);
    for k = 1:numel(branches)
        bi = branches(k).i;
        bj = branches(k).j;
        ys = 1.0 / (branches(k).r + 1j * branches(k).x);
        bs = 1j * branches(k).b / 2.0;
        Y(bi, bi) = Y(bi, bi) + ys + bs;
        Y(bj, bj) = Y(bj, bj) + ys + bs;
        Y(bi, bj) = Y(bi, bj) - ys;
        Y(bj, bi) = Y(bj, bi) - ys;
    end
    for k = 1:numel(xfmrs)
        bi = xfmrs(k).i;
        bj = xfmrs(k).j;
        ys = 1.0 / (xfmrs(k).r + 1j * xfmrs(k).x);
        t  = xfmrs(k).t1 / xfmrs(k).t2;
        a  = t * exp(1j * deg2rad(xfmrs(k).ang1));
        Y(bi, bi) = Y(bi, bi) + ys / (abs(a)^2);
        Y(bj, bj) = Y(bj, bj) + ys;
        Y(bi, bj) = Y(bi, bj) - ys / conj(a);
        Y(bj, bi) = Y(bj, bi) - ys / a;
    end
end

function [V, S, iter] = solve_power_flow(net, Y)
    nb    = numel(net.buses);
    sbase = net.sbase;
    Pspec = zeros(nb, 1);
    Qspec = zeros(nb, 1);

    for k = 1:numel(net.loads)
        bi = net.loads(k).i;
        Pspec(bi) = Pspec(bi) - net.loads(k).pl / sbase;
        Qspec(bi) = Qspec(bi) - net.loads(k).ql / sbase;
    end
    for k = 1:numel(net.gens)
        bi = net.gens(k).i;
        Pspec(bi) = Pspec(bi) + net.gens(k).pg / sbase;
        Qspec(bi) = Qspec(bi) + net.gens(k).qg / sbase;
    end

    Vm = [net.buses.vm].';
    Va = zeros(nb, 1);
    for k = 1:numel(net.gens)
        Vm(net.gens(k).i) = net.gens(k).vs;
    end

    ide  = [net.buses.ide].';
    pq   = find(ide == 1);
    pv   = find(ide == 2);
    pvpq = [pv; pq];

    for iter = 1:25
        V = Vm .* exp(1j * Va);
        Ibus = Y * V;
        S = V .* conj(Ibus);
        dP = Pspec(pvpq) - real(S(pvpq));
        dQ = Qspec(pq)   - imag(S(pq));
        mis = [dP; dQ];
        if max(abs(mis)) < 1e-11
            break;
        end
        dV     = diag(V);
        dI     = diag(Ibus);
        dVnorm = diag(V ./ Vm);
        dS_dVa = 1j * dV * conj(dI - Y * dV);
        dS_dVm = dV * conj(Y * dVnorm) + conj(dI) * dVnorm;

        J = [real(dS_dVa(pvpq, pvpq)), real(dS_dVm(pvpq, pq));
             imag(dS_dVa(pq,   pvpq)), imag(dS_dVm(pq,   pq))];
        dx = J \ mis;
        n1 = numel(pvpq);
        Va(pvpq) = Va(pvpq) + dx(1:n1);
        Vm(pq)   = Vm(pq)   + dx(n1+1:end);
    end
    V = Vm .* exp(1j * Va);
    S = V .* conj(Y * V);
end

function [A, B] = sat_quad_params(E1, SE1, E2, SE2)
    if SE2 <= 0
        A = 1e9; B = 0.0;
        return;
    end
    if SE1 <= 0
        A = E1;
    else
        k = sqrt((E1 * SE1) / (E2 * SE2));
        A = (E1 - k * E2) / (1.0 - k);
    end
    B = (E2 * SE2) / ((E2 - A)^2);
end

function se = sat_quad_eval(E, A, B)
    if E > A
        se = B * ((E - A)^2) / E;
    else
        se = 0.0;
    end
end

function [x0, sys] = init_dynamic_models(net, dyn, V0, S0, pLoad, qLoad, w0)
    ng = numel(net.gens);
    sbase = net.sbase;

    sys.ng     = ng;
    sys.w0     = w0;
    sys.sbase  = sbase;
    sys.genBus = [net.gens.i].';
    sys.mbase  = [net.gens.mbase].';

    % Unpack GENROU parameters
    G = dyn.genrou;
    sys.Tdo_p  = G(:, 1);  sys.Tdo_pp = G(:, 2);
    sys.Tqo_p  = G(:, 3);  sys.Tqo_pp = G(:, 4);
    sys.H      = G(:, 5);  sys.D      = G(:, 6);
    sys.Xd     = G(:, 7);  sys.Xq     = G(:, 8);
    sys.Xd_p   = G(:, 9);  sys.Xq_p   = G(:, 10);
    sys.Xd_pp  = G(:, 11); sys.Xl     = G(:, 12);

    % Derived subtransient coefficients
    sys.Kd1   = (sys.Xd_pp - sys.Xl) ./ (sys.Xd_p - sys.Xl);
    sys.Kd2   = (sys.Xd_p - sys.Xd_pp) ./ (sys.Xd_p - sys.Xl);
    sys.Kq1   = (sys.Xd_pp - sys.Xl) ./ (sys.Xq_p - sys.Xl);
    sys.Kq2   = (sys.Xq_p - sys.Xd_pp) ./ (sys.Xq_p - sys.Xl);
    sys.Gd_fb = (sys.Xd_p - sys.Xd_pp) ./ ((sys.Xd_p - sys.Xl).^2);
    sys.Gq_fb = (sys.Xq_p - sys.Xd_pp) ./ ((sys.Xq_p - sys.Xl).^2);

    % Generator Norton admittance on system base
    sys.Yg_sys = 1.0 ./ (1j * sys.Xd_pp .* (sbase ./ sys.mbase));

    % Unpack IEEET1 parameters
    E = dyn.ieeet1;
    sys.TR    = E(:, 1);  sys.KA    = E(:, 2);  sys.TA = E(:, 3);
    sys.VRMAX = E(:, 4);  sys.VRMIN = E(:, 5);
    sys.KE    = E(:, 6);  sys.TE    = E(:, 7);
    sys.KF    = E(:, 8);  sys.TF    = E(:, 9);
    sys.SatA  = zeros(ng, 1);
    sys.SatB  = zeros(ng, 1);

    sys.isHygov = dyn.isHygov;
    sys.hygov   = dyn.hygov;
    sys.tgov1   = dyn.tgov1;
    sys.Vref    = zeros(ng, 1);
    sys.Pref    = zeros(ng, 1);

    % 14 states per generator:
    % [1:6]   GENROU: delta, dw, Eqp, Edp, psikd, psikq
    % [7:10]  IEEET1: VM, VR, Efd, xF
    % [11:14] GOV:    HYGOV [ef, xc, g, q]  or  TGOV1 [x1, x2, 0, 0]
    x0 = zeros(ng, 14);

    for k = 1:ng
        bi = sys.genBus(k);
        [sys.SatA(k), sys.SatB(k)] = sat_quad_params(E(k,11), E(k,12), E(k,13), E(k,14));

        % Machine terminal power & current in machine base
        Sg_sys = S0(bi) + (pLoad(bi) + 1j * qLoad(bi));
        Sg_m   = Sg_sys * (sbase / sys.mbase(k));
        Vt     = V0(bi);
        It_m   = conj(Sg_m / Vt);

        % Rotor angle & d-q projection (Vd + j*Vq = j*Vt*exp(-j*delta))
        Eq_bar = Vt + 1j * sys.Xq(k) * It_m;
        delta0 = angle(Eq_bar);
        Vdq    = 1j * Vt   * exp(-1j * delta0);
        Idq    = 1j * It_m * exp(-1j * delta0);
        Vd = real(Vdq); Vq = imag(Vdq);
        Id = real(Idq); Iq = imag(Idq);

        % GENROU states
        Eqp0   = Vq + sys.Xd_p(k) * Id;
        Edp0   = (sys.Xq(k) - sys.Xq_p(k)) * Iq;
        psikd0 = Eqp0 - (sys.Xd_p(k) - sys.Xl(k)) * Id;
        psikq0 = -Edp0 - (sys.Xq_p(k) - sys.Xl(k)) * Iq;
        Efd0   = Eqp0 + (sys.Xd(k) - sys.Xd_p(k)) * Id;

        % IEEET1 states
        VM0 = abs(Vt);
        SE0 = sat_quad_eval(Efd0, sys.SatA(k), sys.SatB(k));
        VR0 = (sys.KE(k) + SE0) * Efd0;
        sys.Vref(k) = VM0 + VR0 / sys.KA(k);
        xF0 = Efd0;

        % Governor states
        Pm0 = Vd * Id + Vq * Iq; % Ra = 0
        if sys.isHygov(k)
            gp = sys.hygov{k};
            R = gp(1); At = gp(10); qNL = gp(12);
            q0 = Pm0 / At + qNL;
            g0 = q0;
            c0 = g0;
            sys.Pref(k) = R * c0;
            gInit = [0.0, c0, g0, q0];
        else
            gp = sys.tgov1{k};
            R = gp(1);
            sys.Pref(k) = R * Pm0;
            gInit = [Pm0, Pm0, 0.0, 0.0];
        end

        x0(k, :) = [delta0, 0.0, Eqp0, Edp0, psikd0, psikq0, ...
                    VM0, VR0, Efd0, xF0, gInit];
    end
end

function luFac = factor_network(Ydyn, sys, genOn, faultBus, faultZ_pu)
    Y = Ydyn;
    for k = 1:sys.ng
        if genOn(k)
            bi = sys.genBus(k);
            Y(bi, bi) = Y(bi, bi) + sys.Yg_sys(k);
        end
    end
    if faultBus > 0
        Y(faultBus, faultBus) = Y(faultBus, faultBus) + 1.0 / faultZ_pu;
    end
    [L, U, p] = lu(Y, 'vector');
    luFac.L = L;
    luFac.U = U;
    luFac.p = p;
end

function [V, Epp_d, Epp_q] = solve_network(x, luFac, sys, genOn, nb)
    In    = zeros(nb, 1);
    Epp_d = zeros(sys.ng, 1);
    Epp_q = zeros(sys.ng, 1);

    for k = 1:sys.ng
        if ~genOn(k), continue; end
        delta = x(k, 1);
        Eqp   = x(k, 3);  Edp   = x(k, 4);
        psikd = x(k, 5);  psikq = x(k, 6);

        psid_pp =  sys.Kd1(k) * Eqp + sys.Kd2(k) * psikd;
        psiq_pp = -sys.Kq1(k) * Edp + sys.Kq2(k) * psikq;
        Epp_q(k) =  psid_pp;
        Epp_d(k) = -psiq_pp;

        Epp_bar = (Epp_q(k) - 1j * Epp_d(k)) * exp(1j * delta);
        bi = sys.genBus(k);
        In(bi) = In(bi) + Epp_bar * sys.Yg_sys(k);
    end

    V = luFac.U \ (luFac.L \ In(luFac.p));
end

function [dx, Pe_mw, Qe_mvar] = eval_rhs(x, V, Epp_d, Epp_q, sys, genOn)
    dx      = zeros(size(x));
    Pe_mw   = zeros(sys.ng, 1);
    Qe_mvar = zeros(sys.ng, 1);

    for k = 1:sys.ng
        if ~genOn(k), continue; end

        delta = x(k, 1);  dw    = x(k, 2);
        Eqp   = x(k, 3);  Edp   = x(k, 4);
        psikd = x(k, 5);  psikq = x(k, 6);
        VM    = x(k, 7);  VR    = x(k, 8);
        Efd   = x(k, 9);  xF    = x(k, 10);

        Vt  = V(sys.genBus(k));
        Vdq = 1j * Vt * exp(-1j * delta);
        Vd  = real(Vdq);
        Vq  = imag(Vdq);

        % Machine-base stator currents (Ra = 0, X''d = X''q)
        Id = (Epp_q(k) - Vq) / sys.Xd_pp(k);
        Iq = (Vd - Epp_d(k)) / sys.Xd_pp(k);

        Pe_m = Vd * Id + Vq * Iq;
        Qe_m = Vq * Id - Vd * Iq;
        Pe_mw(k)   = Pe_m * sys.mbase(k);
        Qe_mvar(k) = Qe_m * sys.mbase(k);

        % --- Governor ---
        if sys.isHygov(k)
            ef = x(k, 11); xc = x(k, 12); gpos = x(k, 13); q = x(k, 14);
            gp = sys.hygov{k};
            R = gp(1); r = gp(2); Tr = gp(3); Tf = gp(4); Tg = gp(5);
            VELM = gp(6); GMAX = gp(7); GMIN = gp(8);
            Tw = gp(9); At = gp(10); Dturb = gp(11); qNL = gp(12);

            c = min(max(xc + ef / r, GMIN), GMAX);
            e = sys.Pref(k) - dw - R * c;
            def_dt = (e - ef) / Tf;
            dxc_dt = ef / (r * Tr);
            if (c >= GMAX && dxc_dt > 0) || (c <= GMIN && dxc_dt < 0)
                dxc_dt = 0.0;
            end
            dg_dt = min(max((c - gpos) / Tg, -VELM), VELM);
            if (gpos >= GMAX && dg_dt > 0) || (gpos <= GMIN && dg_dt < 0)
                dg_dt = 0.0;
            end
            h     = (q / max(gpos, 1e-4))^2;
            dq_dt = (1.0 - h) / Tw;
            Pm    = At * h * (q - qNL) - Dturb * gpos * dw;
            dx(k, 11:14) = [def_dt, dxc_dt, dg_dt, dq_dt];
        else
            x1 = x(k, 11); x2 = x(k, 12);
            gp = sys.tgov1{k};
            R = gp(1); T1 = gp(2); VMAX = gp(3); VMIN = gp(4);
            T2 = gp(5); T3 = gp(6); Dt = gp(7);

            dx1_dt = ((sys.Pref(k) - dw) / R - x1) / T1;
            if (x1 >= VMAX && dx1_dt > 0) || (x1 <= VMIN && dx1_dt < 0)
                dx1_dt = 0.0;
            end
            dx2_dt = (x1 - x2) / T3;
            Pm     = x2 + (T2 / T3) * (x1 - x2) - Dt * dw;
            dx(k, 11:12) = [dx1_dt, dx2_dt];
        end

        % --- GENROU ---
        Te = Epp_q(k) * Iq + Epp_d(k) * Id;
        Tm = Pm / (1.0 + dw);

        ddelta = sys.w0 * dw;
        ddw    = (Tm - Te - sys.D(k) * dw) / (2.0 * sys.H(k));

        dpsikd = (Eqp - psikd - (sys.Xd_p(k) - sys.Xl(k)) * Id) / sys.Tdo_pp(k);
        XadIfd = Eqp + (sys.Xd(k) - sys.Xd_p(k)) * ...
            (Id - sys.Gd_fb(k) * (psikd + (sys.Xd_p(k) - sys.Xl(k)) * Id - Eqp));
        dEqp   = (Efd - XadIfd) / sys.Tdo_p(k);

        dpsikq = (-Edp - psikq - (sys.Xq_p(k) - sys.Xl(k)) * Iq) / sys.Tqo_pp(k);
        dEdp   = (-Edp + (sys.Xq(k) - sys.Xq_p(k)) * ...
            (Iq - sys.Gq_fb(k) * (psikq + (sys.Xq_p(k) - sys.Xl(k)) * Iq + Edp))) / sys.Tqo_p(k);

        dx(k, 1:6) = [ddelta, ddw, dEqp, dEdp, dpsikd, dpsikq];

        % --- IEEET1 ---
        Vt_mag = abs(Vt);
        if sys.TR(k) > 1e-6
            dVM     = (Vt_mag - VM) / sys.TR(k);
            VM_used = VM;
        else
            dVM     = 0.0;
            VM_used = Vt_mag;
        end
        if sys.TF(k) > 1e-6
            VF  = (sys.KF(k) / sys.TF(k)) * (Efd - xF);
            dxF = (Efd - xF) / sys.TF(k);
        else
            VF  = 0.0;
            dxF = 0.0;
        end
        dVR = (sys.KA(k) * (sys.Vref(k) - VM_used - VF) - VR) / sys.TA(k);
        if (VR >= sys.VRMAX(k) && dVR > 0) || (VR <= sys.VRMIN(k) && dVR < 0)
            dVR = 0.0;
        end
        SE   = sat_quad_eval(Efd, sys.SatA(k), sys.SatB(k));
        dEfd = (VR - (sys.KE(k) + SE) * Efd) / sys.TE(k);

        dx(k, 7:10) = [dVM, dVR, dEfd, dxF];
    end
end

function x = clamp_states(x, V, sys, genOn)
    for k = 1:sys.ng
        if ~genOn(k), continue; end
        if sys.TR(k) <= 1e-6
            x(k, 7) = abs(V(sys.genBus(k)));
        end
        x(k, 8) = min(max(x(k, 8), sys.VRMIN(k)), sys.VRMAX(k));
        if sys.isHygov(k)
            gp = sys.hygov{k};
            r = gp(2); GMAX = gp(7); GMIN = gp(8);
            x(k, 13) = min(max(x(k, 13), GMIN), GMAX);
            c = x(k, 12) + x(k, 11) / r;
            if c > GMAX
                x(k, 12) = GMAX - x(k, 11) / r;
            elseif c < GMIN
                x(k, 12) = GMIN - x(k, 11) / r;
            end
        else
            gp = sys.tgov1{k};
            VMAX = gp(3); VMIN = gp(4);
            x(k, 11) = min(max(x(k, 11), VMIN), VMAX);
        end
    end
end

function plot_results(t, Vg, fg, Pg, Qg, genBus, eventType)
    if eventType == 1
        tag = 'Gen 32 Trip';
        tlim_f = [2, 30];
        tlim_v = [0, 50];
    else
        tag = 'Bus 16 Fault';
        tlim_f = [2, 20];
        tlim_v = [2, 20];
    end

    % 1. Generator Terminal Voltages
    figure('Name', ['Voltage - ' tag], 'Color', 'w');
    for k = 1:10
        subplot(5, 2, k);
        plot(t, Vg(:, k), 'LineWidth', 1.4); grid on;
        ylabel(sprintf('V%d (pu)', genBus(k)));
        xlim(tlim_v);
        if k >= 9, xlabel('t (s)'); end
    end
    sgtitle(['Generator Terminal Voltage (' tag ')']);

    % 2. Generator Frequencies
    figure('Name', ['Frequency - ' tag], 'Color', 'w');
    for k = 1:10
        subplot(5, 2, k);
        plot(t, fg(:, k), 'LineWidth', 1.4); grid on;
        ylabel(sprintf('f%d (Hz)', genBus(k)));
        xlim(tlim_f);
        if k >= 9, xlabel('t (s)'); end
    end
    sgtitle(['Generator Frequency (' tag ')']);

    % 3. Generator Active Power
    figure('Name', ['Active Power - ' tag], 'Color', 'w');
    for k = 1:10
        subplot(5, 2, k);
        plot(t, Pg(:, k), 'LineWidth', 1.4); grid on;
        ylabel(sprintf('P%d (MW)', genBus(k)));
        xlim(tlim_f);
        if k >= 9, xlabel('t (s)'); end
    end
    sgtitle(['Generator Active Power (' tag ')']);

    % 4. Generator Reactive Power
    figure('Name', ['Reactive Power - ' tag], 'Color', 'w');
    for k = 1:10
        subplot(5, 2, k);
        plot(t, Qg(:, k), 'LineWidth', 1.4); grid on;
        ylabel(sprintf('Q%d (MVAR)', genBus(k)));
        xlim([0, 50]);
        if k >= 9, xlabel('t (s)'); end
    end
    sgtitle(['Generator Reactive Power (' tag ')']);
end