function testMixedAssessment39()
%TESTMIXEDASSESSMENT39 Synthetic detector checks. No simulation required.
    t=(0:0.01:20).'; n=numel(t);
    base.t=t; base.genBus=[30 31 35 38]; base.kind={'SM','SM','GFL','GFM'};
    base.busIDs=[base.genBus 18]; base.inertia=[4 8 0 0];
    base.config=struct('event','fault','on',1,'off',1.12);
    base.f=60.02*ones(n,4);
    base.angle=0.02*2*pi*t+[.1 .5 -.2 .9];
    base.V=ones(n,5);
    base.V(t>=1 & t<1.12,:)=.14;
    base.site=struct('mode',zeros(n,1),'P',158*ones(n,1));
    base.iRef=[nan(n,2) ones(n,2)];
    base.iLim=base.iRef; base.iCv=base.iRef; base.aw=0*base.iRef;
    base.maxAlgebraicResidual=1e-11;
    check(base,'stable');           % common rotation and transient sag
    r=base;
    r.angle(:,1)=r.angle(:,1)+2*pi*max(t-1,0);
    r.f(t>=1,1)=r.f(t>=1,1)+1;
    s=check(r,'unstable');
    assert(abs(s.tLoss-2)<0.02 && s.tConfirmed-s.tLoss>=0.20-1e-9);
    assert(isequal(s.lossPair,[30 31]));
    assert(s.tailSlip && ~s.resynchronized && ~s.tailCoherent);
    a=r; a.f(t>3,1)=base.f(t>3,1); a.angle(t>3,1)=base.angle(t>3,1)+4*pi;
    s=check(a,'unstable');
    assert(s.tailCoherent && s.resynchronized && ~s.tailSlip);
    r.maxAlgebraicResidual=1e-2;
    check(r,'numerical');           % bad residual invalidates a slip
    r=base;
    r.angle(t>=1,1)=r.angle(t>=1,1)+2*pi;
    check(r,'inconclusive');        % jump alone is not a sustained slip
    r=base; r.V(t<.5,1)=.84;
    check(r,'inconclusive');        % unacceptable initial voltage
    r=base;
    r.site.mode(t>=1.05 & t<8)=1; r.site.mode(t>=8 & t<9)=3;
    r.site.P(t>=1.05 & t<9)=30;
    s=check(r,'stable');
    assert(abs(s.tBackup-1.05)<1e-9 && s.tRecovery==8 && s.tOnline==9);
    r.site.mode(t>=9 & t<13)=3;
    check(r,'inconclusive');        % seven seconds since recovery
    r.site.mode(t>=1.05)=1;
    check(r,'inconclusive');        % power still supplied by battery
    r=base;
    r.V(t>18,1:2)=.25;
    check(r,'unstable');
    r=base;
    r.angle(:,3)=r.angle(:,3)+2*pi*max(t-2,0);
    r.f(t>=2,3)=r.f(t>=2,3)+1;
    check(r,'inconclusive');        % PLL alone is insufficient
    r.V(t>=2,1)=1+.11*sin(4*pi*t(t>=2));
    check(r,'unstable');
    r.f(end,3)=NaN;
    check(r,'numerical');
    fprintf('testMixedAssessment39 passed.\n');
end

function s=check(r,state)
    s=assessMixed39(r);
    assert(strcmp(s.status,state),'Expected %s, got %s (%s).',state,s.status,s.reason);
end
