function d = branch(name,fromBus,toBus,zSeries,bTotal,tap)
% Two-port positive-sequence pi branch with the tap on the from side.
% zSeries = r+jx (pu); bTotal is total charging susceptance (pu).
% A phase-shifting transformer uses tap = ratio*exp(1i*angleRadians).
    if nargin<5, bTotal=0; end
    if nargin<6, tap=1; end
    validateattributes(zSeries,{'numeric'},{'scalar','finite','nonzero'});
    validateattributes(tap,{'numeric'},{'scalar','finite','nonzero'});
    validateattributes(bTotal,{'numeric'},{'scalar','finite','real'});
    if fromBus==toBus, error('devices:Branch','Branch endpoints must be distinct.'); end
    ys=1/zSeries; sh=1i*bTotal/2;
    Y=[(ys+sh)/abs(tap)^2, -ys/conj(tap); -ys/tap, ys+sh];
    d=devices.admittance(name,[fromBus;toBus],Y);
end
