function [V,iLoad,residual] = siteVoltage(E,h,k,a)
% Exact positive-sequence interface for one dynamic load at internal bus k.
% E solves the stamped network without the computing current. h = Y^-1 e_k.
% I = A V/|V| + G V. Write Vs = r*exp(j*theta) and solve
% |E_k|^2 = |(1+h_k*G)*r + h_k*A|^2 on the high-voltage branch.
    z = h(k);
    c = 1+z*a.conductance;
    d = z*a.activeCurrent;
    b = real(conj(c)*d);
    aa = abs(c)^2;
    disc = b^2+aa*(abs(E(k))^2-abs(d)^2);
    if aa<eps || disc < -1e-12*max(1,abs(E(k))^2)
        error('grid:VoltageCollapse','No high-voltage site solution at bus row %d.',k);
    end
    r = (-b+sqrt(max(disc,0)))/aa;
    if r<=1e-8
        error('grid:VoltageCollapse','Near-zero site voltage at row %d.',k);
    end
    vs = r*E(k)/(c*r+d);
    iLoad = (a.activeCurrent/r+a.conductance)*vs;
    V = E-h*iLoad;
    residual = abs(V(k)-vs);
end
