function [rates, Pm] = tgov1(x,k,dw,sys)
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
    rates = [dx1_dt, dx2_dt, 0, 0];
end
