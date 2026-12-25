function testBenchmark()
%TESTBENCHMARK Fast checks of the three presets and the public runner.
    a=systemConfig(); b=systemConfig('voltageBand','B');
    assert(isempty(a.site.relay.reconnectBand) && a.site.relay.reconnect==.2);
    assert(isequal(b.site.relay.reconnectBand,[.95 1.05]));
    b.site.relay.reconnectBand=[];
    assert(isequaln(a,b));
    d=systemConfig('reconnectionDelay','B');
    assert(d.site.relay.reconnect==2 && isequaln(a,systemConfig('reconnectionDelay','A')));
    d.site.relay.reconnect=.2; assert(isequaln(a,d));
    for k={'AA','AB','BA','BB'}
        assert(isequaln(systemConfig('envelope',k{1}),mixedConfig39(k{1})));
    end
    % A short record can check channels but cannot certify stability.
    a.event='none'; a.stop=.5;
    a.site.relay.returnGate=@(t,v,x) min(v-.95,1.05-v);
    q=runBenchmark(a);
    assert(strcmp(q.summary.status,'inconclusive'));
    assert(max(abs(q.r.site.P-158))<1e-7 && max(abs(q.r.f(:)-60))<1e-7);
    assert(all(q.r.site.mode==0) && all(q.r.site.returnTimer==0));
    disp('testBenchmark passed.');
end
