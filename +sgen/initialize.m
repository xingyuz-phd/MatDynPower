function [x0, sys] = initialize(net, dyn, V0, S0, pLoad, qLoad, w0)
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
        [sys.SatA(k), sys.SatB(k)] = sgen.saturationFit(E(k,11), E(k,12), E(k,13), E(k,14));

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
        SE0 = sgen.saturation(Efd0, sys.SatA(k), sys.SatB(k));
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
