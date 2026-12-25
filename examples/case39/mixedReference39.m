function h = mixedReference39(r)
%MIXEDREFERENCE39 Remove coherent rotation and the prefault angle offsets.
% Inputs are continuous electrical state angles in radians, never angle(V).
% Do not unwrap a real angle state a second time during asynchronous runs.
    h.sm=find(strcmpi(r.kind,'SM'));
    h.ibr=find(~strcmpi(r.kind,'SM'));
    weights=double(r.inertia(h.sm));
    assert(numel(h.sm)>=2 && all(isfinite(weights) & weights>0), ...
        'At least two online synchronous machines with H*MVA are needed.');
    weights=weights(:)/sum(weights);
    h.fCOI=r.f(:,h.sm)*weights;
    h.angleCOI=r.angle(:,h.sm)*weights;
    h.hz=r.f-h.fCOI;
    h.on=double(r.config.on); h.off=double(r.config.off);
    if isfield(r.config,'event') && strcmpi(r.config.event,'none')
        h.on=r.t(1); h.off=r.t(1);
    end
    h.pre=find(r.t<h.on,1,'last');
    if isempty(h.pre), h.pre=1; end
    da=r.angle-h.angleCOI;
    h.deg=(da-da(h.pre,:))*(180/pi);
end
