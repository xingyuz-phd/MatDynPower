function [dx, Pe_mw, Qe_mvar] = derivatives(x, V, Epp_d, Epp_q, sys, genOn)
    dx      = zeros(size(x));
    Pe_mw   = zeros(sys.ng, 1);
    Qe_mvar = zeros(sys.ng, 1);

    for k = 1:sys.ng
        if ~genOn(k), continue; end

        delta = x(k, 1);  dw    = x(k, 2);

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

        if sys.isHygov(k)
            [dx(k,11:14), Pm] = sgen.hygov(x,k,dw,sys);
        else
            [dx(k,11:14), Pm] = sgen.tgov1(x,k,dw,sys);
        end
        dx(k,1:6) = sgen.genrou(x,k,sys,Id,Iq,Epp_q(k),Epp_d(k),Pm);
        dx(k,7:10) = sgen.ieeet1(x,k,sys,Vt);
    end
end
