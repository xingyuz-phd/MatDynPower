function rates = ieeet1(x,k,sys,Vt)
    VM=x(k,7); VR=x(k,8); Efd=x(k,9); xF=x(k,10);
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
    SE   = sgen.saturation(Efd, sys.SatA(k), sys.SatB(k));
    dEfd = (VR - (sys.KE(k) + SE) * Efd) / sys.TE(k);

    rates = [dVM, dVR, dEfd, dxF];
end
