function testBandResults(q)
%TESTBANDRESULTS Check a synchronized full-order comparison without rerunning it.
% q=runBenchmark('voltageBand'); addpath('tests'); testBandResults(q);
    if nargin==0, q=runBenchmark('voltageBand'); end
    assert(numel(q)==2,'Expected the open and band-qualified pair.');
    a=q(1).r; b=q(2).r; sa=q(1).summary; sb=q(2).summary;
    ca=a.config; cb=b.config;
    assert(ca.faultBus==3 && abs(ca.off-ca.on-.2666)<1e-10);
    assert(isequal(ca.openLine,[3 4]) && isfield(ca.site.relay,'detector'));
    assert(isempty(ca.site.relay.reconnectBand));
    assert(isequal(cb.site.relay.reconnectBand,[.95 1.05]));
    cb.site.relay.reconnectBand=[];
    assert(isequaln(ca,cb) && isequaln(a.solverOptions,b.solverOptions));
    assert(ca.site.relay.reconnect==.2 && ca.site.relay.delay==.2);
    assert(strcmp(sa.status,'unstable') && strcmp(sb.status,'stable'));
    assert(isfinite(sa.tOnline) && sa.tLoss>sa.tOnline && sa.tConfirmed>=sa.tLoss+.2-1e-9);
    assert(sa.smPoleSlip && isfinite(sa.lossPair(2)));
    assert(isfinite(sb.tOnline) && sb.endTime>=32-1e-10);
    assert(sa.maxResidual<1e-6 && sb.maxResidual<1e-6);
    assert(abs(sa.tBackup-sb.tBackup)<1e-10 && sa.tRecovery<sb.tRecovery);
    first=a.site.vrtTrace; second=b.site.vrtTrace;
    k=find(first(:,1)<=sa.tRecovery+1e-10);
    assert(max(max(abs(first(k,1:7)-second(k,1:7))))<1e-7);
    for item=q
        tr=item.r.site.vrtTrace;
        assert(max(abs(diff(tr(:,1))-.0005))<1e-10);
        assert(abs(tr(end,1)-item.r.t(end))<1e-9);
        ev=item.summary.events;
        for t=reshape(ev(ev(:,2)==3,1),1,[])
            last=round(t/.0005)+1; window=last-400:last;
            assert(abs(tr(last,8)-.2)<1e-9 && all(tr(window,7)==0));
            band=item.r.config.site.relay.reconnectBand;
            if ~isempty(band)
                assert(all(tr(window,3)>=band(1)-1e-10 & tr(window,3)<=band(2)+1e-10));
            end
        end
    end
    fprintf('Band pair passed. First qualifying slip %.3f s after online completion.\n',sa.tLoss-sa.tOnline);
end
