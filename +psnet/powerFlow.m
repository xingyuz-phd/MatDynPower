function [V, S, iter] = powerFlow(net, Y)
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
    mismatch = [Pspec(pvpq)-real(S(pvpq)); Qspec(pq)-imag(S(pq))];
    if any(~isfinite(V)) || norm(mismatch,inf)>1e-9
        error('grid:PowerFlow','Power flow failed. Residual %.3g pu.',norm(mismatch,inf));
    end
end
