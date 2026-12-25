function fig = plotBenchmark(results)
%PLOTBENCHMARK Compare recorded trajectories without extending short runs.
% plotBenchmark(runBenchmark('voltageBand'))
% Compare the first slipping rotor pair across all cases, or 32-34 by default.
% For all source trajectories use r.angle, r.f and mixedReference39(r).
    setupMatDynPower();
    fig=figure('Color','white','Name','39-bus VRT benchmark');
    names=cell(1,numel(results)); colors=lines(max(2,numel(results)));
    styles={'-','--','-.',':'};
    pair=[32 34];
    for k=1:numel(results)
        p=results(k).summary.lossPair;
        if all(isfinite(p)), pair=p; break; end
    end
    labels={sprintf('Angle change, %d - %d (deg)',pair),sprintf('Frequency, %d - %d (Hz)',pair), ...
        'Site draw (MW)','Local voltage (pu)','Return timer (s)'};
    for k=1:numel(results)
        r=results(k).r; h=mixedReference39(r); s=results(k).summary;
        a=find(r.genBus==pair(1)); b=find(r.genBus==pair(2));
        y=[h.deg(:,a)-h.deg(:,b), r.f(:,a)-r.f(:,b), r.site.P, ...
            abs(r.V(:,r.busIDs==r.config.site.bus)), r.site.returnTimer];
        names{k}=sprintf('Run %d (%s)',k,s.status);
        for j=1:5
            subplot(5,1,j); hold on
            args={'Color',colors(k,:),'LineWidth',1.1, ...
                'LineStyle',styles{1+mod(k-1,numel(styles))}};
            t=r.t; z=y(:,j);
            if j==5 && isfield(r.site,'vrtLog')
                [t,z]=timerTrace(r);
            elseif (j==3 || j==4) && strcmp(r.config.event,'fault')
                % Show the left limit explicitly on the sparse prefault grid.
                for instant=[r.config.on r.config.off]
                    i=find(t>=instant-1e-10,1);
                    if ~isempty(i) && i>1
                        t=[t(1:i-1);t(i);t(i:end)];
                        z=[z(1:i-1);z(i-1);z(i:end)];
                    end
                end
            end
            plot(t,z,args{:});
            ylabel(labels{j}); box on
        end
    end
    subplot(5,1,1); legend(names,'Location','northwest');
    subplot(5,1,5); xlabel('Time (s)');
end

function [t,v]=timerTrace(r)
% Use event times so a dwell completed between samples reaches its limit.
    t=r.t(1); v=0; start=NaN;
    for e=reshape(r.site.vrtLog,1,[])
        if strcmp(e.event,'return start')
            start=e.time; t(end+1)=start; v(end+1)=0;
        elseif isfinite(start) && any(strcmp(e.event,{'recovery','return reset','online'}))
            t(end+1:end+2)=e.time; v(end+1:end+2)=[e.time-start 0];
            start=NaN;
        end
    end
    t(end+1)=r.t(end); v(end+1)=r.site.returnTimer(end);
end
