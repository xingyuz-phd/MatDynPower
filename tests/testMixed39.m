function report=testMixed39()
%TESTMIXED39 Check port equivalence at the renewable replacement buses.
    c=mixedConfig39('AA');
    base=c; base.ibr=[]; % evaluate the underlying RAW generator injections
    [m0,s0]=makeCase39(base); a0=mdp.assemble(m0);
    report.machineResidual=norm(mdp.equations(0,a0.z0,a0),inf);
    assert(all(strcmp(s0.kind,'SM')) && numel(s0.genBus)==10);
    [m,s]=makeCase39(c); a=mdp.assemble(m);
    [f0,i0]=mdp.equations(0,a0.z0,a0);
    [f,i]=mdp.equations(0,a.z0,a);
    assert(nnz(strcmp(s.kind,'SM'))==8 && strcmp(s.kind{s.genBus==35},'GFL') ...
        && strcmp(s.kind{s.genBus==38},'GFM'));
    assert(isequal(m0.V0,m.V0) && isequal(m0.Y,m.Y));
    report.portMWMvar=0;
    for k=1:numel(m.devices)
        b=a.ports{k}; ds=m.V0(b).*conj(i{k}-i0{k})*s.systemMVA;
        report.portMWMvar=max(report.portMWMvar,max(abs(ds)));
    end
    assert(report.portMWMvar<1e-8 && max(abs(f0))<1e-8);
    report.differential=max(abs(f(~a.algebraic)));
    report.algebraic=max(abs(f(a.algebraic)));
    report.siteMWMvar=-m.V0(a.ports{s.siteIndex})*conj(i{s.siteIndex}+i{s.auxIndex})*s.systemMVA;
    assert(abs(report.siteMWMvar-complex(158,30))<1e-7 && max(abs(f))<1e-8);
    for p={'AB','BA','BB'}
        alt=makeCase39(mixedConfig39(p{1})); u=mdp.assemble(alt);
        assert(isequal(alt.Y,m.Y) && isequal(u.z0,a.z0) && isequal(u.M,a.M));
        assert(isequal([alt.events.time],[m.events.time]));
    end
    % Verify neutral directions and damping at the shared equilibrium.
    report.modes=smallSignal39(c);
    assert(numel(report.modes.nearZeroModes)==2 && report.modes.rightmostNonNeutral<0);
    report.modes=rmfield(report.modes,'spectrum');
    disp(report);
end
