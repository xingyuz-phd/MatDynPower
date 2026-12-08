function rates = genrou(x,k,sys,Id,Iq,EqSub,EdSub,Pm)
    dw=x(k,2); Eqp=x(k,3); Edp=x(k,4); psikd=x(k,5); psikq=x(k,6); Efd=x(k,9);
    % --- GENROU ---
    Te = EqSub * Iq + EdSub * Id;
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

    rates = [ddelta, ddw, dEqp, dEdp, dpsikd, dpsikq];
end
