function testBenchmark()
%TESTBENCHMARK Fast checks of the three presets and the public runner.
    a=systemConfig(); b=systemConfig('voltageBand','B');
    assert(isempty(a.site.relay.reconnectBand) && a.site.relay.reconnect==.2);
    assert(isequal(b.site.relay.reconnectBand,[.95 1.05]));
    b.site.relay.reconnectBand=[];
    assert(isequaln(a,b));
    assert(isequal(a.openLine,[3 4]) && abs(a.off-a.on-.2666)<1e-12);
    original=systemConfig('voltageBand','A','originalFault');
    legacy=systemConfig('voltageBand','A','legacy');
    assert(~isfield(original,'openLine') && ~isfield(legacy,'openLine'));
    assert(abs(original.off-original.on-.27326)<1e-12 && original.off==legacy.off);
    assert(~isfield(legacy.site.relay,'detector') && legacy.site.relay.delay==.05);
    assert(isequal(legacy.site.relay.envelopeMaxTime,[1 1.5]));
    assert(isequaln(original.site.relay,a.site.relay) && a.site.relay.delay==.2);
    assert(isequal(a.site.relay.envelopeMaxTime,[2 2]));
    % Check the shunt and both ends of the line stamp independently.
    [model,~]=makeCase39(a); Y0=model.Y;
    changes=model.events([model.events.time]>=a.on);
    assert(numel(changes)==3 && changes(3).time==a.off);
    for k=1:3
        [model,~]=changes(k).apply(changes(k).time,model,{});
        if k==1, assert(abs(model.Y(3,3)-Y0(3,3)-345^2/(100*7i))<1e-9); end
        if k==2, assert(norm(model.Y-Y0,inf)<1e-9); end
    end
    y=1/(.0013+.0213i); expected=Y0;
    expected(3:4,3:4)=expected(3:4,3:4)-[y+.1107i -y;-y y+.1107i];
    assert(norm(model.Y-expected,inf)<1e-9);
    d=systemConfig('reconnectionDelay','B');
    assert(d.site.relay.reconnect==2 && isequaln(a,systemConfig('reconnectionDelay','A')));
    d.site.relay.reconnect=.2; assert(isequaln(a,d));
    for k={'AA','AB','BA','BB'}
        assert(isequaln(systemConfig('envelope',k{1}),mixedConfig39(k{1})));
    end
    ref=systemConfig('envelope','AA'); assert(ref.site.relay.reconnect==.5);
    old=systemConfig('envelope','AA','legacy'); assert(old.site.relay.reconnect==5);
    % A short record can check channels but cannot certify stability.
    a.event='none'; a.stop=.5;
    a.site.relay.returnGate=@(t,v,x) min(v-.95,1.05-v);
    q=runBenchmark(a);
    assert(strcmp(q.summary.status,'inconclusive'));
    assert(max(abs(q.r.site.P-158))<1e-7 && max(abs(q.r.f(:)-60))<1e-7);
    assert(all(q.r.site.mode==0) && all(q.r.site.returnTimer==0));
    disp('testBenchmark passed.');
end
