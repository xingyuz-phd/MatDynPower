function s = assessMixed39(r)
%ASSESSMIXED39 Screen a sampled, closed-loop 39-bus trajectory.
% s.status is stable, unstable, inconclusive or numerical. s.tLoss is the
% first qualifying sample; s.tConfirmed is the sample confirming dwell.
% Stability demands a settling interval after both clearing and UPS return.
% Never infer a pole slip from a voltage angle, an UPS trip or solver exit.
    c=r.config; q=mixedCriteria39();
    if isfield(c,'criteria'), q=mixedCriteria39(c.criteria); end
    t=r.t(:); p=r.site.P(:); m=r.site.mode(:); v=abs(r.V);
    s=struct('status','numerical','reason','Invalid or nonfinite trajectory', ...
        'thresholds',q,'endTime',NaN,'tLoss',NaN,'tConfirmed',NaN, ...
        'lossPair',[NaN NaN],'tBackup',NaN,'tRecovery',NaN,'tOnline',NaN, ...
        'events',zeros(0,2),'observed',NaN,'maxResidual',NaN, ...
        'maxSMSpreadDeg',NaN,'maxSMSpreadHz',NaN,'maxIBRDeviationDeg',NaN, ...
        'maxRef',NaN,'maxLim',NaN,'maxCv',NaN,'maxAW',NaN, ...
        'tailSpreadHz',NaN,'tailFreqErrHz',NaN,'tailVmin',NaN,'tailVmax',NaN, ...
        'tailSiteMW',NaN,'tailSiteError',NaN,'tailSwingDeg',NaN,'priorSwingDeg',NaN, ...
        'initialVmin',NaN,'initialVmax',NaN,'smPoleSlip',false, ...
        'tailSlip',false,'tailCoherent',false,'resynchronized',false);
    if isempty(t), return; end
    s.endTime=t(end);
    if isfield(r.site,'states')
        energy=r.site.states(:,1:4);
        if any(~isfinite(energy(:))) || any(energy(:)<=0)
            s.reason='Nonpositive or invalid capacitor energy'; return
        end
    end
    ib=~strcmpi(r.kind,'SM');
    data={t,p,m,v,r.f,r.angle,r.iRef(:,ib),r.iLim(:,ib),r.iCv(:,ib),r.aw(:,ib)};
    if isfield(r,'Pgen'), data{end+1}=r.Pgen; end
    if isfield(r,'Qgen'), data{end+1}=r.Qgen; end
    if any(diff(t)<=0) || any(~ismember(m,0:3)), return; end
    for k=1:numel(data)
        z=data{k};
        if size(z,1)~=numel(t) || any(~isfinite(z(:))), return; end
    end
    if isfield(r,'maxAlgebraicResidual')
        s.maxResidual=r.maxAlgebraicResidual;
        if ~isfinite(s.maxResidual) || s.maxResidual>q.maxResidual
            s.reason='Excessive algebraic residual'; return
        end
    end
    if isfield(r,'initialResidual') && (~isfinite(r.initialResidual) || r.initialResidual>q.maxResidual)
        s.reason='Inconsistent initialization'; return
    end
    h=mixedReference39(r); sm=h.sm; after=t>=h.off-1e-10;
    s.initialVmin=min(min(v(1:h.pre,:))); s.initialVmax=peakAbs(v(1:h.pre,:));
    s.maxSMSpreadDeg=max(spanOf(h.deg(:,sm),2));
    s.smPoleSlip=s.maxSMSpreadDeg>=360*q.smTurns;
    s.maxSMSpreadHz=max(spanOf(r.f(:,sm),2));
    if any(ib)
        s.maxIBRDeviationDeg=peakAbs(h.deg(:,ib));
        s.maxRef=peakAbs(r.iRef(:,ib)); s.maxLim=peakAbs(r.iLim(:,ib));
        s.maxCv=peakAbs(r.iCv(:,ib)); s.maxAW=peakAbs(r.aw(:,ib));
    end
    s.events=modeChanges(r,t,m);
    s.tBackup=eventAt(s.events,1,'first');
    s.tRecovery=eventAt(s.events,3,'first');
    s.tOnline=eventAt(s.events,0,'last');
    last=h.off;
    if isfinite(s.tOnline), last=max(last,s.tOnline); end
    s.observed=t(end)-last;
    tail=t>=t(end)-q.tail-1e-10;
    prior=t>=t(end)-2*q.tail-1e-10 & ~tail;
    s.tailVmin=min(min(v(tail,:))); s.tailVmax=peakAbs(v(tail,:));
    s.tailFreqErrHz=peakAbs(r.f(tail,:)-q.nominalHz);
    s.tailSpreadHz=max(spanOf(r.f(tail,:),2));
    s.tailSiteMW=mean(p(tail));
    s.tailSiteError=max(abs(p(tail)-p(h.pre)))/max(abs(p(h.pre)),eps);
    s.tailSwingDeg=max(spanOf(h.deg(tail,:),1));
    if any(prior), s.priorSwingDeg=max(spanOf(h.deg(prior,:),1)); end
    s.status='inconclusive';
    if (t(h.pre)>=h.on && h.off>h.on) || s.initialVmin<q.minV || s.initialVmax>q.maxV
        s.reason='Prefault voltage unavailable or outside operating limits'; return
    end
    if ~any(after)
        s.reason='No observation after clearing'; return
    end
    if any(diff(t(t>=h.on-1e-10))>q.maxGap+1e-9)
        s.reason='Samples too sparse to verify dwell'; return
    end
    swingsOK=s.tailSwingDeg<=q.smallSwingDeg || s.tailSwingDeg<=q.decayRatio*s.priorSwingDeg;
    s.tailCoherent=t(end)-h.off>=2*q.tail-1e-9 && s.tailSpreadHz<=q.spreadHz && ...
        s.tailFreqErrHz<=q.freqErrHz && swingsOK;

    % A complete electrical turn relative to another rotor must continue
    % with signed slip. A transient speed peak or a common drift is benign.
    if s.smPoleSlip
        for ia=1:numel(sm)-1
            a=sm(ia);
            for b=reshape(sm(ia+1:end),1,[])
                da=h.deg(:,a)-h.deg(:,b); df=r.f(:,a)-r.f(:,b);
                for signum=[1 -1]
                    mask=after & signum*da>=360*q.smTurns & signum*df>=q.slipHz;
                    [k,j]=dwell(t,mask,q.smDwell,false);
                    if mask(end)
                        [lastSlip,~]=dwell(t,mask,q.smDwell,true);
                        s.tailSlip=s.tailSlip || ~isempty(lastSlip);
                    end
                    if ~isempty(k) && (~isfinite(s.tLoss) || t(k)<s.tLoss)
                        s.tLoss=t(k); s.tConfirmed=t(j);
                        pair=[r.genBus(a) r.genBus(b)];
                        if signum<0, pair=fliplr(pair); end
                        s.lossPair=pair;
                        s.reason=sprintf('SM %d advances past SM %d with sustained slip',pair);
                    end
                end
            end
        end
    end
    % Deep voltage depression must involve the same buses to the end.
    lowStart=nan(size(v,2),1);
    for b=find(v(end,:)<q.collapseV)
        [k,~]=dwell(t,after & v(:,b)<q.collapseV,q.collapseDwell,true);
        if ~isempty(k), lowStart(b)=t(k); end
    end
    lows=sort(lowStart(isfinite(lowStart)));
    if numel(lows)>=q.collapseBuses
        when=lows(q.collapseBuses);
        if ~isfinite(s.tLoss) || when<s.tLoss
            s.tLoss=when; s.tConfirmed=t(find(t>=when+q.collapseDwell-1e-10,1));
            s.lossPair=[NaN NaN]; s.reason='Sustained post-clear multi-bus undervoltage';
        end
    end
    % Require renewed phase drift *after* clearing, reliable terminal
    % voltage, and a simultaneous voltage swing away from the IBR bus.
    for a=reshape(h.ibr,1,[])
        loc=r.busIDs==r.genBus(a);
        if nnz(loc)~=1, continue; end
        drift=sign(h.hz(end,a));
        mask=after & drift*h.hz(:,a)>=q.slipHz & v(:,loc)>=q.ibrMinV;
        [k,j]=dwell(t,mask,q.ibrDwell,true);
        if isempty(k), continue; end
        turns=drift*(h.deg(k:end,a)-h.deg(k,a))/360;
        cross=find(turns>=q.ibrTurns,1);
        if isempty(cross), continue; end
        j=max(j,k+cross-1);
        remote=spanOf(v(k:j,~loc),1);
        if max(remote)>=q.remoteSwingV && (~isfinite(s.tLoss) || t(j)<s.tLoss)
            s.tLoss=t(k+cross-1); s.tConfirmed=t(j);
            s.lossPair=[r.genBus(a) NaN];
            s.reason=sprintf('Sustained IBR %d phase drift with network voltage swings',r.genBus(a));
        end
    end
    if isfinite(s.tLoss)
        % A resynchronized rotor pair still lost first-swing synchronism.
        % Record the late recovery separately from the instability label.
        s.resynchronized=isfinite(s.lossPair(1)) && s.tailCoherent && ...
            t(end)-s.tConfirmed>=q.tail-1e-9;
        s.status='unstable'; return
    end

    % Narrow or shrinking COI-relative angular oscillations in equal
    % terminal windows guard against classifying a growing swing as settled.
    if s.smPoleSlip || s.maxIBRDeviationDeg>=360
        s.reason='Complete phase turn without corroborating sustained loss';
    elseif any(m(tail)~=0)
        s.reason='Site has not remained online';
    elseif s.observed<q.observation-1e-9
        s.reason='Observe longer after clearing and UPS return';
    elseif s.tailSiteError>q.siteTolerance
        s.reason='Site MW outside recovery tolerance';
    elseif s.tailVmin<q.minV || s.tailVmax>q.maxV
        s.reason='Voltage has not settled';
    elseif s.tailFreqErrHz>q.freqErrHz || s.tailSpreadHz>q.spreadHz
        s.reason='Frequency has not settled';
    elseif ~swingsOK
        s.reason='Relative oscillations need a longer observation';
    else
        s.status='stable'; s.reason='Synchronized, settled and site power restored';
    end
end

function z=spanOf(x,dim)
    z=max(x,[],dim)-min(x,[],dim);
end

function z=peakAbs(x)
    z=max(abs(x(:)));
end

function [k,j]=dwell(t,mask,seconds,atEnd)
    k=[]; j=[];
    starts=find(diff([false; mask])==1);
    stops=find(diff([mask; false])==-1);
    ok=t(stops)-t(starts)>=seconds-1e-10;
    if atEnd, ok=ok & stops==numel(t); end
    z=find(ok,1);
    if isempty(z), return; end
    k=starts(z); j=find(t>=t(k)+seconds-1e-10,1);
end

function e=modeChanges(r,t,m)
% Prefer exact controller times, including back-to-back short modes.
% As fallbacks use the stored contexts and finally sampled mode changes.
    if isfield(r,'events') && iscell(r.events) && size(r.events,2)>=2
        [~,code]=ismember(r.events(:,2),{'online','backup','bypass','recovery'});
        use=code>0;
        if any(use)
            e=[cell2mat(r.events(use,1)) code(use)-1];
            e=e(e(:,1)<=t(end)+1e-10,:);
            if ~isempty(e), return; end
        end
    end
    if isfield(r.site,'vrtLog') && ~isempty(r.site.vrtLog)
        log=r.site.vrtLog;
        if iscell(log) && all(cellfun(@isstruct,log(:))), log=[log{:}]; end
        if isstruct(log)
            [~,code]=ismember({log.event},{'online','backup','bypass','recovery'});
            e=[[log.time].' code(:)-1];
            e=e(e(:,2)>=0 & e(:,1)<=t(end)+1e-10,:);
            if ~isempty(e), return; end
        end
    end
    idx=find(diff(m)~=0)+1;
    e=[t(idx) m(idx)];
    if isempty(idx) || ~isfield(r,'devices'), return; end
    ii=find(cellfun(@(d) isfield(d,'name') && strcmp(d.name,'site_computing'),r.devices),1);
    if isempty(ii) || ~isfield(r.devices{ii},'context'), return; end
    ctx=r.devices{ii}.context;
    for j=1:numel(idx)
        k=idx(j); d=ctx{k};
        if isfield(d,'mode') && isfield(d.mode,'time')
            time=d.mode.time;
            if time>=t(k-1)-1e-10 && time<=t(k)+1e-10, e(j,1)=time; end
        end
    end
end

function time=eventAt(events,mode,order)
    k=find(events(:,2)==mode,1,order);
    if isempty(k), time=NaN; else, time=events(k,1); end
end
