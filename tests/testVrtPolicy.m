function testVrtPolicy()
%TESTVRTPOLICY Exercise descriptor guards and fixed-step relay supervision.
% From repository root: setupMatDynPower; addpath('tests'); testVrtPolicy
% Applied terminal-voltage steps isolate the state machine. The network
% integration and its operating-point consistency are tested separately.
    model=devices.dataCenter();
    p=model.parameters(60);
    cfg=pnnl39.config('matched','legacy');
    cfg.work.waveAt=Inf;
    aa=pnnl39.vrtPolicy(cfg,'A','A');
    ab=pnnl39.vrtPolicy(cfg,'A','B');
    ba=pnnl39.vrtPolicy(cfg,'B','A');
    bb=pnnl39.vrtPolicy(cfg,'B','B');
    original=cfg.site.relay;
    assert(isequal(rmfield(aa.site.relay,{'envelopeMaxTime','reconnectBand'}),original));
    assert(isequal(aa.site.relay.low,ab.site.relay.low));
    assert(isequal(ba.site.relay.low,bb.site.relay.low));
    assert(ba.site.relay.reconnect==aa.site.relay.reconnect && isempty(ba.site.relay.reconnectBand));
    assert(isequal(ab.site.relay.reconnectBand,bb.site.relay.reconnectBand));
    for elapsed=[0 0.1 0.45 0.75 1 1.4 1.5 1.8 2 3]
        [lo,hi]=model.envelopeAt(original,elapsed);
        [a,b]=model.envelopeAt(aa.site.relay,elapsed);
        assert(isequal([lo hi],[a b]));
        assert(abs(a-interp1(original.low(:,1),original.low(:,2),min(1,elapsed)))<1e-12);
        assert(abs(b-interp1(original.high(:,1),original.high(:,2),min(1.5,elapsed)))<1e-12);
        [c,d]=model.envelopeAt(bb.site.relay,elapsed);
        assert(abs(c-interp1(bb.site.relay.low(:,1),bb.site.relay.low(:,2),min(2,elapsed)))<1e-12);
        assert(d==b);
    end
    custom=bb.site.relay; custom.envelopeMaxTime=[0.15 Inf];
    [lo,hi]=model.envelopeAt(custom,3);
    assert(abs(lo-0.35)<1e-12 && abs(hi-1.1)<1e-12);
    make=@(c) model.fromOperatingPoint('dc',18,1,p,160,100,c.work,c.site.relay,[]);
    % The short 0.4 pu sag warrants a request in A only. At 49 ms the
    % relay must still wait; a cleared short request cannot leak into later sags.
    for trial={cfg,aa,ab,ba,bb}
        c=trial{1}; d=make(c);
        d=step(d,5,1);
        d=step(d,6,0.4);
        d=step(d,6.049,0.4);
        assert(strcmp(d.context.mode.name,'online'));
        assert(d.context.requested==(c.site.relay.low(1,2)>0.4));
        d=step(d,6.0495,1);
        d=step(d,6.051,1);
        assert(isnan(d.context.mode.requestSince) && strcmp(d.context.mode.name,'online'));
        d=step(d,7,0.4); d=step(d,7.05,0.4);
        assert(strcmp(d.context.mode.name,'backup')==(c.site.relay.low(1,2)>0.4));
    end
    % 0.92 pu clears the trip request in A and B but does not qualify
    % for B return. A and unmodified matched must agree to timer precision.
    for trial={cfg,aa,ba}
        d=step(make(trial{1}),5,1);
        d=step(d,6,0.3); d=step(d,6.05,0.3);
        d=step(d,6.1,0.92); d=step(d,11.099,0.92);
        assert(strcmp(d.context.mode.name,'backup') && d.context.mode.normalSince==6.1);
        d.x0(6)=0.5/p.ki(2); % synthetic 0.5 pu discharge sets a 1 s recovery
        d=step(d,11.1,0.92);
        assert(strcmp(d.context.mode.name,'recovery'));
        d=step(d,12.1,0.92);
        assert(strcmp(d.context.mode.name,'online'));
    end
    % Cross each side of the return band without changing the envelope
    % request. Clearing only the envelope is insufficient to rearm B.
    custom=ab;
    custom.site.relay.reconnectBand=[];
    custom.site.relay.returnGate=@(t,v,x) min(v-.95,1.05-v);
    for trial={ab,bb,custom}
        d=step(make(trial{1}),5,1);
        d=step(d,6,0.3); d=step(d,6.05,0.3);
        d=step(d,6.1,0.92);
        assert(~d.context.requested && isnan(d.context.mode.normalSince));
        d=step(d,7,0.95); d=step(d,8.8,0.94);
        assert(isnan(d.context.mode.normalSince));
        d=step(d,9,1.05); d=step(d,10.99,1.06);
        assert(isnan(d.context.mode.normalSince));
        d=step(d,11,1); d=step(d,12.999,1);
        assert(strcmp(d.context.mode.name,'backup'));
        d.x0(6)=0.5/p.ki(2);
        d=step(d,13,1);
        assert(strcmp(d.context.mode.name,'recovery'));
        log=d.context.vrtLog;
        assert(isequal([log(strcmp({log.event},'return reset')).time],[8.8 10.99]));
        assert(isequal([log(strcmp({log.event},'return start')).time],[7 9 11]));
        d=step(d,13.1,0.2); d=step(d,13.15,0.2);
        assert(strcmp(d.context.mode.name,'backup'));
        % A repeated request cancels the previous return timer.
        d=step(d,14,1); d=step(d,15.5,0.2);
        assert(d.context.requested && isnan(d.context.mode.normalSince));
        d=step(d,15.8,1); d=step(d,16,1);
        assert(strcmp(d.context.mode.name,'backup') && d.context.mode.normalSince==15.8);
    end
    % The historical supervisor samples at accepted times. Exercise the
    % same voltage steps, including a dwell reset and completed re-entry.
    r=bb.site.relay; m=model.mode(); x=model.initial(p,1,0.8);
    entries=[5 1;6 0.3;6.05 0.3;6.1 0.92;7 1;8.9 0.94;9 1;10.9 1;11 1;12 1];
    expected={'online','online','backup','backup','backup','backup','backup','backup','recovery','online'};
    for k=1:size(entries,1)
        if k==9, x(6)=0.5/p.ki(2); end
        [m,x]=model.supervisor(entries(k,1),entries(k,2),x,p,m,r,[]);
        assert(strcmp(m.name,expected{k}));
    end
    disp('VRT policy, guard, timer and supervisor tests passed.');
end

function d=step(d,t,v)
    for k=1:12
        [x,c,changed]=d.settle(t,d.x0,v,d.context);
        d.x0=x; d.context=c;
        if ~changed
            g=d.guards(t,x,v,c);
            assert(all(isfinite(g)) && all(g<0));
            return
        end
    end
    error('testVrtPolicy:Chatter','Relay did not settle at %.9g s.',t);
end
