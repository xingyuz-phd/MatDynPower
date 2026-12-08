function x = limit(x, V, sys, genOn)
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
