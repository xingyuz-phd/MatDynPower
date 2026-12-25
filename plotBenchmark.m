function fig = plotBenchmark(results,folder)
%PLOTBENCHMARK Inspect recorded runs or export a complete study.
%   fig = plotBenchmark(q)                   interactive overview only
%   plotBenchmark(q,folder)                  export a recorded preset pair
%   plotBenchmark('reconnectionDelay')       simulate and export the pair
%   plotBenchmark()                          simulate and export voltageBand
% Named studies write to results/<study> under the repository root. Assign
% the output to request the overview as well. Exports use renderBenchmark39.
    root=setupMatDynPower();
    if nargin==0, results='voltageBand'; end
    exporting=nargin>=2;
    if ischar(results) || (isstring(results) && isscalar(results))
        studies={'voltageBand','reconnectionDelay','envelope'};
        id=find(strcmpi(char(results),studies),1);
        if isempty(id)
            error('plotBenchmark:Study','Choose voltageBand, reconnectionDelay or envelope.');
        end
        if ~exporting, folder=fullfile(root,'results',studies{id}); end
        results=runBenchmark(studies{id});
        exporting=true;
    end
    if ~isstruct(results) || isempty(results) || ~all(isfield(results,{'r','summary'}))
        error('plotBenchmark:Records','Provide the records returned by runBenchmark.');
    end
    if exporting
        renderBenchmark39(results,folder);
        if nargout==0, return; end
    end
    fig=overview(results);
end

function fig=overview(q)
% Keep each time grid intact, including short runs and control-clock samples.
    n=numel(q); runs=cell(1,n); names=cell(1,n);
    for k=1:n
        runs{k}=channels(q(k));
    end
    pair=runs{1}.pair; site=runs{1}.site;
    for k=2:n
        if ~strcmp(runs{k}.pair,pair), pair=''; end
        if ~strcmp(runs{k}.site,site), site=''; end
    end
    for k=1:n
        names{k}=runName(q(k),k,n);
        if isempty(pair), names{k}=[names{k} ', ' runs{k}.pair]; end
        if isempty(site), names{k}=[names{k} ', ' runs{k}.site]; end
    end
    if isempty(pair), pair='Machine pair'; end
    if isempty(site), site='Site'; end
    labels={{pair,'Angle change (deg)'},{pair,'Frequency (Hz)'}, ...
        'Site draw (MW)',[site ' voltage (pu)'],'Return timer (s)'};
    font='Times New Roman';
    % Use explicit positions so the plotting areas have equal widths.
    legendRows=1;
    if n>2 || sum(cellfun(@numel,names))>100, legendRows=n; end
    height=745+24*(legendRows-1);
    fig=figure('Color','w','NumberTitle','off','Name','39-bus VRT benchmark', ...
        'Units','pixels','Position',[60 45 865 height]);
    try
        ax=cell(1,5); key=cell(1,n);
        tmin=min(cellfun(@(a) a.t(1),runs));
        tmax=max(cellfun(@(a) a.t(end),runs));
        if tmin==tmax, tmax=tmin+1; end
        gap=11; panel=(745-46-47-4*gap)/5;
        for j=1:5
            pos=[.127 (47+(5-j)*(panel+gap))/height .848 panel/height];
            ax{j}=axes('Parent',fig,'Units','normalized','Position',pos, ...
                'Tag',sprintf('benchmark%d',j),'FontName',font,'FontSize',10, ...
                'Box','on','TickDir','in','LineWidth',.75,'Layer','top', ...
                'XGrid','on','YGrid','on','GridLineStyle',':', ...
                'GridColor',[.80 .80 .80],'GridAlpha',1,'XLim',[tmin tmax]);
            range=[Inf -Inf];
            for k=1:n
                [t,v]=panelData(runs{k},j);
                [color,style]=stroke(k);
                obj=line('Parent',ax{j},'XData',t,'YData',v, ...
                    'Tag',sprintf('run%d',k),'DisplayName',names{k}, ...
                    'Color',color,'LineStyle',style,'LineWidth',1.05);
                if j==1, key{k}=obj; end
                range=[min(range(1),min(v)) max(range(2),max(v))];
            end
            span=diff(range);
            if span<1e-7, span=max(1,abs(range(1))); end
            set(ax{j},'YLim',range+[-1 1]*.09*span);
            ylabel(ax{j},labels{j},'FontName',font,'FontSize',10,'Interpreter','none');
            if j<5, set(ax{j},'XTickLabel',[]); end
        end
        xlabel(ax{5},'Time (s)','FontName',font,'FontSize',11);
        linkaxes([ax{:}],'x');
        orient='horizontal';
        if legendRows>1, orient='vertical'; end
        pos=get(ax{1},'Position');
        lg=legend(ax{1},[key{:}],names,'Orientation',orient,'Location','northoutside');
        set(lg,'FontName',font,'FontSize',10,'Box','off','Interpreter','none');
        set(ax{1},'Position',pos);
        set(lg,'Units','normalized');
        lp=get(lg,'Position');
        lp(1)=max(0,min(1-lp(3),pos(1)+(pos(3)-lp(3))/2));
        lp(2)=(1+pos(2)+pos(4)-lp(4))/2;
        set(lg,'Position',lp);
    catch err
        if ishandle(fig), close(fig); end
        rethrow(err);
    end
end

function out=channels(q)
    r=q.r; c=r.config;
    sm=r.genBus(strcmpi(r.kind,'SM'));
    pair=[32 34];
    if isfield(c,'faultBus') && c.faultBus==2, pair=[32 39]; end
    if ~all(ismember(pair,sm)), pair=sm(1:2); end
    out.pair=sprintf('SM %d - SM %d',pair(1),pair(2));
    out.site=sprintf('Bus %d',c.site.bus);
    a=find(r.genBus==pair(1)); b=find(r.genBus==pair(2));
    h=mixedReference39(r);
    out.t=r.t(:);
    out.y=[h.deg(:,a)-h.deg(:,b),r.f(:,a)-r.f(:,b), ...
        r.site.P(:),abs(r.V(:,r.busIDs==c.site.bus))];
    out.steps=[];
    if strcmpi(c.event,'fault'), out.steps=[c.on c.off]; end
    if isfield(r.site,'vrtTrace') && ~isempty(r.site.vrtTrace)
        z=r.site.vrtTrace;
        keep=z(:,1)>=out.t(1)-1e-10 & z(:,1)<=out.t(end)+1e-10;
        out.timer=z(keep,[1 8]);
    else
        out.timer=[out.t,r.site.returnTimer(:)];
    end
end

function [t,v]=panelData(s,j)
    if j==5
        t=s.timer(:,1); v=s.timer(:,2); return
    end
    t=s.t; v=s.y(:,j);
    if j==3 || j==4
        % A topology jump at a saved instant must not become a diagonal
        % ramp over the preceding output interval.
        for at=s.steps
            i=find(abs(t-at)<1e-10,1);
            if ~isempty(i) && i>1
                t=[t(1:i-1);t(i);t(i:end)];
                v=[v(1:i-1);v(i-1);v(i:end)];
            end
        end
    end
end

function name=runName(q,k,n)
    c=q.r.config; relay=c.site.relay;
    id=sprintf('Run %d',k);
    if n==2, id=char('A'+k-1); end
    if isfield(c,'faultBus') && c.faultBus==2 && isfield(c,'policy')
        if n==2, id=char(c.policy); else, id=[id ' ' char(c.policy)]; end
    end
    if isfield(relay,'returnGate') && ~isempty(relay.returnGate)
        band='custom gate';
    elseif isempty(relay.reconnectBand)
        band='no band';
    else
        band=sprintf('%g-%g pu',relay.reconnectBand);
    end
    delay=sprintf('%g ms',1000*relay.reconnect);
    if relay.reconnect>=1, delay=sprintf('%g s',relay.reconnect); end
    name=sprintf('%s, %s, %s (%s)',id,delay,band,char(q.summary.status));
end

function [color,style]=stroke(k)
    gray=[0 .55 .18 .43 .70 .30];
    styles={'-','--','-.',':','-','--',':','-.'};
    color=gray(1+mod(k-1,numel(gray)))*[1 1 1];
    style=styles{1+mod(k-1,numel(styles))};
end


