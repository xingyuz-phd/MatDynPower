function x = initial(p,v,u)
% Online equilibrium at the solved terminal voltage and local PSU workload.
    validateattributes(v,{'numeric'},{'real','finite','scalar','positive'});
    validateattributes(u,{'numeric'},{'real','finite','scalar','nonnegative'});
    chip = p.alpha*u;
    d = 1 - 12*p.Rpfc*chip;
    if d < 0, error('dc:PFC','Requested workload exceeds the PFC equilibrium limit.'); end
    G = 6*chip/(1 + sqrt(d));
    pInput = G + p.Rvsi*(G^2 + p.C(2)^2);
    d = v^2 - 4*p.Rafe*pInput;
    if d < 0, error('dc:AFE','No online equilibrium at the requested terminal voltage.'); end
    iAFE = 2*pInput/(v + sqrt(d));
    x = [p.C/2; [iAFE;0;G;G;chip]./p.ki];
end
