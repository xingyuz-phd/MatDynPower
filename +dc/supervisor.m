function [m,x] = supervisor(t,v,x,p,m,r,schedule)
% Combine the EMT time-voltage envelope with the paper's UPS transition resets.
% An explicit mode schedule overrides automatic trips for controlled experiments.
    target = m.name;
    if ~isempty(schedule)
        k = find(schedule(:,1)<=t+1e-10,1,'last');
        if ~isempty(k) && k>m.lastSchedule
            names = {'online','backup','bypass'};
            target = names{schedule(k,2)+1}; m.lastSchedule = k;
        end
    else
        outside = v<r.band(1) || v>r.band(2);
        if outside && isnan(m.abnormalSince), m.abnormalSince=t; end
        if ~outside, m.abnormalSince=NaN; end
        tau=0;
        if outside, tau=t-m.abnormalSince; end
        low = envelope(r.low,min(tau,1.0));
        high = envelope(r.high,min(tau,1.5));
        request = t>=r.enable && (v<low || v>high);
        if request
            m.normalSince=NaN;
            if isnan(m.requestSince), m.requestSince=t; end
            if t-m.requestSince>=r.delay-1e-10, target='backup'; end
        else
            m.requestSince=NaN;
            if strcmp(m.name,'backup')
                if isnan(m.normalSince), m.normalSince=t; end
                if t-m.normalSince>=r.reconnect-1e-10, target='online'; end
            end
        end
    end
    if strcmp(target,'online') && strcmp(m.name,'backup'), target='recovery'; end
    if strcmp(target,'recovery') && strcmp(m.name,'recovery') && ...
            m.ibat0+p.ramp*(t-m.time)>=0
        target='online';
    end
    if strcmp(target,m.name), return; end
    if strcmp(target,'recovery')
        [~,a] = dc.evaluate(t,x,p,v,0,m);
        m.ibat0=a.iBat; x(5)=0;
    end
    if strcmp(m.name,'backup'), x(6)=0; end % reset after capturing recovery current
    if strcmp(target,'backup'), x(5)=0; end
    if strcmp(target,'bypass') || strcmp(m.name,'bypass'), x(7)=0; end
    m.name=target; m.time=t;
end

function y = envelope(table,t)
    k=find(table(:,1)<=t,1,'last');
    if k==size(table,1), y=table(end,2); return; end
    w=(t-table(k,1))/(table(k+1,1)-table(k,1));
    y=table(k,2)+w*(table(k+1,2)-table(k,2));
end
