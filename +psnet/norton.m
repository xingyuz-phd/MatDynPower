function [V, Epp_d, Epp_q] = norton(x, luFac, sys, genOn, nb)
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
