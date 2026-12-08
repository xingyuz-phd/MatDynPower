function [dx,a] = evaluate(t,x,p,v,u,m,algebraicPort)
% Reduced balanced three-phase RMS model from DC_RMS_Normal / DC_RMS_Bypass.
% Four energies, followed by AFE, battery, VSI, PFC and buck PI integrals.
    volts = sqrt(max(2*x(1:4)./p.C,1e-8));
    e = 1-volts([1;1;2;3;4]);
    cmd = p.kp.*e + p.ki.*x(5:9);
    sr = ~strcmp(m.name,'backup');
    si = ~strcmp(m.name,'bypass');
    bp = ~si;
    mb = ~sr;
    switch m.name
        case 'backup'
            ib = -cmd(2);
        case 'recovery'
            ib = min(0,m.ibat0+p.ramp*(t-m.time));
        case {'online','bypass'}
            ib = 0;
        otherwise
            error('dc:Mode','Unknown operating mode %s.',m.name);
    end
    ia = sr*cmd(1);
    id = si*cmd(3);
    iq = si*p.C(2)*volts(2);
    G = cmd(4);
    iL = cmd(5);
    % Standalone evaluations eliminate the two port equations. A descriptor
    % solve supplies their unknowns and uses the same power-balance equations.
    iaCommand = ia;
    bypassCommand = bp*G;
    bypassG = bypassCommand;
    if nargin>=7
        ia = algebraicPort(1);
        bypassG = algebraicPort(2);
    end
    pPsu = si*volts(2)^2*G + v^2*bypassG;         % all three phases
    pEq = pPsu/3*(1-p.Rpfc*G);                    % one PFC phase
    pVsiAC = volts(2)*id;
    pVsiDC = pVsiAC + p.Rvsi*(id^2+iq^2);
    pAFE = v*ia-p.Rafe*ia^2;
    pBat = p.vBat*ib;
    pBuckIn = volts(4)*iL;
    pChip = volts(4)^2*p.alpha*u;
    dx = [p.wb*[pAFE-pVsiDC-pBat; pVsiAC-si*pPsu; pEq-pBuckIn; pBuckIn-pChip];
          [sr;mb;si;1;1].*e];
    a.activeCurrent = iaCommand;  % aligned with terminal voltage, site-base pu
    a.conductance = bypassCommand;  % extra bypass admittance, site-base pu
    a.pGrid = v*ia+v^2*bypassG;
    a.iBat = ib;
    a.volts = volts;
    a.pChip = 3*pChip;
    a.pBattery = pBat;
end
