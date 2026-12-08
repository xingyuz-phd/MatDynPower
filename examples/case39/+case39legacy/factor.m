function luFac = factor(Ydyn, sys, genOn, faultBus, faultZ_pu)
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
