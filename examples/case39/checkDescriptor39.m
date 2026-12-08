function checkDescriptor39(fullStudy)
%CHECKDESCRIPTOR39 Compare the assembled DAE with the source-aligned reference.
% The reference uses fixed-step Heun; the descriptor solve uses adaptive BDF/NDF.
    if nargin==0, fullStudy=false; end
    opts=struct('RelTol',2e-7,'AbsTol',1e-9,'MaxStep',0.005);
    c=pnnl39.config('matched');
    c.dt=0.0001; c.stride=10;
    c.event='fault'; c.on=0.020; c.off=0.070; c.stop=0.160;
    c.site.relay.enable=0; c.site.relay.delay=0.008; c.site.relay.reconnect=0.03;
    c.work.waveAt=0.130;
    [r,study]=runDescriptor39(c,(0:0.001:c.stop).',opts);
    reference=case39legacy.simulateReference(c);
    k=r.busIDs==18;
    assert(abs(study.siteMVA-157.50800019445)<1e-6);
    assert(abs(abs(r.V(1,k))-1.03082655533526)<1e-8);
    assert(abs(r.site.P(1)-158)<1e-6 && abs(r.site.Q(1)-30)<1e-6);
    % Sample coincident event times from the post-event records on both sides.
    refVolts=interp1(reference.t,abs(reference.V(:,k)),r.t,'linear');
    [~,faultIdx]=min(abs(r.t-c.on));
    assert(abs(abs(r.V(faultIdx,k))-refVolts(faultIdx))<5e-5);
    % Compare dynamic trajectories away from the two solver-specific relay
    % switching instants. Differences in detection time are checked separately.
    backup=find(r.site.mode==1,1); recovery=find(r.site.mode==3,1);
    refBackup=find(reference.site.mode==1,1); refRecovery=find(reference.site.mode==3,1);
    assert(~isempty(backup) && ~isempty(recovery) && ~isempty(refBackup) && ~isempty(refRecovery));
    assert(abs(r.t(backup)-reference.t(refBackup))<=0.0011);
    assert(abs(r.t(recovery)-reference.t(refRecovery))<=0.0011);
    assert(max(abs(r.site.itMW(r.site.mode==1)))<1e-6);
    smooth=abs(r.t-c.on)>0.002 & abs(r.t-c.off)>0.002 & ...
           abs(r.t-r.t(backup))>0.003 & abs(r.t-r.t(recovery))>0.003;
    dv=max(abs(abs(r.V(smooth,k))-refVolts(smooth)));
    pref=interp1(reference.t,reference.site.P,r.t(smooth),'linear');
    dp=max(abs(r.site.P(smooth)-pref));
    assert(dv<0.005 && dp<1.5,'Matched fault deviations: %.6g pu and %.6g MW.',dv,dp);
    assert(min(r.site.work)<0.3 && all(isfinite(r.site.volts(:))));
    fprintf('Descriptor matched fault: max comparison error %.5g pu and %.5g MW.\n',dv,dp);

    c=pnnl39.config('baseline'); c.dt=0.0001; c.stride=10;
    c.event='trip'; c.on=0.02; c.stop=0.05;
    r=runDescriptor39(c,(0:0.001:c.stop).',opts);
    ref=case39legacy.simulateReference(c);
    off=r.genBus==c.tripBus; post=r.t>c.on+1e-6;
    assert(max(abs(r.Pgen(post,off)))<1e-6);
    refF=interp1(ref.t,ref.f,r.t,'linear');
    df=max(max(abs(r.f-refF)));
    assert(df<0.002,'Generator trip deviated %.6g Hz from the reference.',df);
    fprintf('Descriptor generator trip: max speed-channel error %.5g Hz.\n',df);

    if fullStudy
        c=pnnl39.config('emt');
        sample=unique([0:0.025:c.stop,c.on,c.off,20.001,20.3,21.7]).';
        r=runDescriptor39(c,sample,struct('RelTol',2e-6,'AbsTol',2e-8,'MaxStep',0.04));
        vmin=min(abs(r.V(:,r.busIDs==18))); peak=max(r.site.P);
        assert(abs(vmin-0.30943)<0.02 && any(r.site.mode==1) && max(r.site.work)>1);
        fprintf('Descriptor 30 s EMT-timing example: %.5f pu minimum, %.3f MW sampled peak.\n',vmin,peak);
    end
end
