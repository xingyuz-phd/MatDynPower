function Y = admittance(nb, branches, xfmrs)
    Y = zeros(nb, nb);
    for k = 1:numel(branches)
        bi = branches(k).i;
        bj = branches(k).j;
        ys = 1.0 / (branches(k).r + 1j * branches(k).x);
        bs = 1j * branches(k).b / 2.0;
        Y(bi, bi) = Y(bi, bi) + ys + bs;
        Y(bj, bj) = Y(bj, bj) + ys + bs;
        Y(bi, bj) = Y(bi, bj) - ys;
        Y(bj, bi) = Y(bj, bi) - ys;
    end
    for k = 1:numel(xfmrs)
        bi = xfmrs(k).i;
        bj = xfmrs(k).j;
        ys = 1.0 / (xfmrs(k).r + 1j * xfmrs(k).x);
        t  = xfmrs(k).t1 / xfmrs(k).t2;
        a  = t * exp(1j * deg2rad(xfmrs(k).ang1));
        Y(bi, bi) = Y(bi, bi) + ys / (abs(a)^2);
        Y(bj, bj) = Y(bj, bj) + ys;
        Y(bi, bj) = Y(bi, bj) - ys / conj(a);
        Y(bj, bi) = Y(bj, bi) - ys / a;
    end
end
