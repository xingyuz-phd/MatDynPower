function [rates, Pm] = hygov(x,k,dw,sys)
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
    rates = [def_dt, dxc_dt, dg_dt, dq_dt];
end
