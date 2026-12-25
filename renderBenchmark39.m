function renderBenchmark39(results,outdir)
%RENDERBENCHMARK39 Export paper and presentation plots of a VRT study.
%   Used by plotBenchmark and the technical report. Only the two supplied
%   records are needed. Run A is solid black and B is dashed gray.
%   MATLAB: vector PDF. Octave: gnuplot with the pdfcairo terminal.
    assert(numel(results)==2,'PDF export needs a pair. Use plotBenchmark(q) for any run count.');
    ca=results(1).r.config; cb=results(2).r.config;
    assert(strcmp(ca.event,'fault') && strcmp(cb.event,'fault') && ...
        ca.on==cb.on && ca.off==cb.off && ca.faultBus==cb.faultBus && ...
        ca.site.bus==cb.site.bus,'Use a matched fault and data center location.');
    assert(ca.site.bus==18 && ismember(ca.faultBus,[2 3]),'Use a 39-bus benchmark preset.');
    if ~isfolder(outdir), mkdir(outdir); end
    c.pair=[32 34]; tag={'A','B'};
    if ca.faultBus==2
        c.pair=[32 39]; tag={ca.policy,cb.policy};
    end
    c.time=Inf;
    for k=1:2
        q=results(k); s=q.summary; relay=q.r.config.site.relay;
        assert(isfield(q.r.site,'vrtTrace') && ~isempty(q.r.site.vrtTrace), ...
            'Export needs a runBenchmark record with the sampled relay trace.');
        if isfinite(s.tLoss), c.time=min(c.time,s.tLoss); end
        c.legend{k}=sprintf('%s    %s (%s)',tag{k},rule(relay),s.status);
    end
    d(1)=record(results(1),c.pair); d(2)=record(results(2),c.pair);
    assert(isequal(d(1).ids,d(2).ids),'The machine buses must match.');
    times=[d(1).events;d(2).events];
    last=max([ca.on+7;times(:,1)+.5]);
    c.xl=[ca.on-.2 min(max(d(1).t(end),d(2).t(end)),ceil(last))];
    assert(diff(c.xl)>0,'The records end before the fault.');
    c.xt=ceil(c.xl(1)):max(1,ceil(diff(c.xl)/10)):c.xl(2);
    c.focus=[ca.on min(ca.on+3,c.xl(2))];
    if isfinite(c.time), c.focus(2)=min(c.xl(2),max(c.focus(2),c.time+.25)); end
    if diff(c.focus)<=0, c.focus=c.xl; end
    c.fast=c.focus(1):max(.5,ceil(diff(c.focus)/5)/2):c.focus(2);
    c.dir=outdir; c.bus=ca.faultBus;
    c.colors=[0 0 0;.55 .55 .55]; c.style={'-','--'};
    c.band=d(2).band;
    if exist('OCTAVE_VERSION','builtin')
        assert(any(strcmp(available_graphics_toolkits(),'gnuplot')), ...
            'Install gnuplot with pdfcairo for Octave PDF export.');
    end
    previous=get(0,'CurrentFigure');
    restore=onCleanup(@() restoreCurrent(previous));
    quantity(c,d,'angle','sm_angles.pdf');
    quantity(c,d,'speed','sm_frequencies.pdf');
    siteFigure(c,d);
    voltageFigure(c,d);
    relayFigure(c,d);
    machineFigure(c,d);
    % The three time-window views and the recovery detail accompany Case 1.
    if ca.faultBus==3 && ca.site.relay.reconnect==.2 && cb.site.relay.reconnect==.2 ...
            && isempty(d(1).band) && ~isempty(c.band) && all([d.tEnd]>=ca.on+2)
        firstReturn(c,d);
        quantity(c,d,'site','site_power.pdf');
        quantity(c,d,'local','site_voltage.pdf');
        recovery(c,d(2));
    end
end

function name=rule(r)
    if r.reconnect<1
        delay=sprintf('%g ms',r.reconnect*1000);
    else
        delay=sprintf('%g s',r.reconnect);
    end
    if isfield(r,'returnGate') && ~isempty(r.returnGate)
        band='custom gate';
    elseif isempty(r.reconnectBand)
        band='no extra band';
    else
        band=sprintf('%.2f-%.2f pu band',r.reconnectBand);
    end
    name=[delay ', ' band];
end

function a=record(q,pair)
    r=q.r; cfg=r.config; a.t=r.t(:); a.tEnd=a.t(end);
    a.fault=[cfg.on cfg.off]; a.events=q.summary.events;
    a.band=cfg.site.relay.reconnectBand;
    if isfield(cfg.site.relay,'returnGate') && ~isempty(cfg.site.relay.returnGate)
        a.band=[]; % a callback overrides the numerical band
    end
    a.delay=cfg.site.relay.reconnect*1e3;
    sm=strcmpi(r.kind,'SM'); a.ids=r.genBus(sm);
    [ok,ix]=ismember(pair,a.ids); assert(all(ok),'Missing benchmark machine.');
    weights=r.inertia(sm); weights=weights(:)/sum(weights);
    theta=r.angle(:,sm); da=theta-theta*weights;
    pre=find(a.t<cfg.on,1,'last'); assert(~isempty(pre),'Missing prefault reference.');
    a.angles=(da-da(pre,:))*(180/pi);
    a.freqs=r.f(:,sm);
    a.angle=a.angles(:,ix(1))-a.angles(:,ix(2));
    a.speed=a.freqs(:,ix(1))-a.freqs(:,ix(2));
    [ok,j]=ismember([cfg.faultBus cfg.site.bus pair(1)],r.busIDs);
    assert(all(ok),'Missing benchmark voltage channel.');
    a.volts=abs(r.V(:,j)); a.local=a.volts(:,2);
    a.site=r.site.P(:); a.ups=r.site.itMW(:); a.ibat=r.site.iBat(:);
    a.mode=r.site.mode(:);
    % Samples are immediately before switching. Keep all control ticks.
    z=r.site.vrtTrace;
    a.tick=z(:,1); a.meter=z(:,3); a.limits=z(:,5:6); a.timer=z(:,8)*1e3;
end

function [f,b]=canvas(c,H,which)
    if nargin<3, which=1:2; end
    f=figure('Visible','off','Units','inches','Position',[.2 .2 505 H]/72, ...
        'Color','white','PaperUnits','inches','PaperPosition',[0 0 505 H]/72, ...
        'PaperSize',[505 H]/72,'InvertHardcopy','off');
    if exist('OCTAVE_VERSION','builtin'), graphics_toolkit(f,'gnuplot'); end
    set(f,'DefaultAxesFontName','Times New Roman','DefaultTextFontName','Times New Roman');
    b=axes('Parent',f,'Position',[0 0 1 1],'XLim',[0 505],'YLim',[0 H],'Visible','off');
    hold(b,'on');
    for k=which
        x=38+226*(k-1); if isscalar(which), x=139; end
        stroke(b,[x x+26],[H-10 H-10],c,k);
        label(b,x+32,10,c.legend{k},10.8,'left');
    end
end

function label(b,x,y,msg,sz,align)
    yl=get(b,'YLim');
    text(b,x,yl(2)-y,msg,'FontSize',sz,'Interpreter','none','Clipping','off', ...
        'HorizontalAlignment',align,'VerticalAlignment','middle');
end

function ax=panel(f,rect,xl,xt,yl,yt,name,showX)
% rect contains left, top, width and height in points.
    dim=get(f,'PaperSize'); H=dim(2)*72;
    ax=axes('Parent',f,'Units','normalized','Position', ...
        [rect(1)/505 1-(rect(2)+rect(4))/H rect(3)/505 rect(4)/H]);
    hold(ax,'on');
    tick=.009; if exist('OCTAVE_VERSION','builtin'), tick=.003; end
    set(ax,'Box','on','XLim',xl,'XTick',xt,'YLim',yl,'YTick',yt, ...
        'XGrid','on','YGrid','on','GridLineStyle',':','GridAlpha',.22, ...
        'TickDir','in','TickLength',[tick tick],'FontSize',10,'LineWidth',.6,'Layer','top');
    if ~isempty(name)
        text(ax,-48/rect(3),.5,name,'Units','normalized','Rotation',90, ...
            'HorizontalAlignment','center','VerticalAlignment','middle','FontSize',10,'Interpreter','none');
    end
    if showX
        set(ax,'XTickLabel',[]);
        for x=xt
            text(ax,(x-xl(1))/diff(xl),-11/rect(4),sprintf('%g',x),'Units','normalized', ...
                'HorizontalAlignment','center','VerticalAlignment','middle','FontSize',10);
        end
        text(ax,.5,-25/rect(4),'Time (s)','Units','normalized', ...
            'HorizontalAlignment','center','VerticalAlignment','middle','FontSize',10.5);
    else
        set(ax,'XTickLabel',[]);
    end
end

function ax=stacked(f,c,i,n,name,yl,yt)
    dim=get(f,'PaperSize'); H=dim(2)*72;
    h=(H-59-(n-1)*10)/n;
    ax=panel(f,[62 24+(i-1)*(h+10) 431 h],c.xl,c.xt,yl,yt,name,i==n);
end

function stroke(ax,x,y,c,k)
    lw=1.05;
    if exist('OCTAVE_VERSION','builtin'), lw=lw*1.85; end
    plot(ax,x,y,'Color',c.colors(k,:),'LineStyle',c.style{k},'LineWidth',lw);
end

function mark(ax,t)
    xl=get(ax,'XLim');
    if t>xl(1) && t<xl(2)
        plot(ax,[t t],get(ax,'YLim'),'Color',[.62 .62 .62],'LineStyle','-','LineWidth',.85);
    end
end

function [x,y]=signal(a,key)
    x=a.t; y=a.(key);
    if strcmp(key,'mode')
        ev=a.events;
        x=[x(1);kron(ev(:,1),[1;1]);x(end)];
        y=kron([y(1);ev(:,2)],[1;1]);
    elseif strcmp(key,'ibat')
        k=a.events(:,2)==0; z=a.events(k,1);
        [x,idx]=sort([x;z]); y=[y;zeros(size(z))]; y=y(idx);
    elseif ~ismember(key,{'angle','speed'})
        % Draw each network discontinuity at the event, not across the
        % sparse prefault output interval.
        for t=a.fault
            k=find(abs(x-t)<1e-9,1);
            if ~isempty(k) && k>1
                x=[x(1:k-1);t;x(k:end)]; y=[y(1:k-1);y(k-1);y(k:end)];
            end
        end
    end
end

function curves(ax,c,d,key)
    for k=1:2
        [x,y]=signal(d(k),key);
        stroke(ax,x,y,c,k);
    end
end

function [yl,yt]=fit(y,yl,yt)
    if ~isempty(yl) && min(y)>=yl(1) && max(y)<=yl(2), return; end
    lo=min(y); hi=max(y); span=max(hi-lo,.01);
    yl=[lo-.075*span hi+.075*span];
    step=10^floor(log10(span/3))*[1 1.5 2 2.5 3 4 5 6 8 10];
    step=step(find(step>=span/3,1));
    yt=step*(ceil(yl(1)/step):floor(yl(2)/step)); yt(yt==0)=0;
end

function quantity(c,d,key,file)
    [f,b]=canvas(c,218); cleanup=onCleanup(@() close(f));
    switch key
        case 'angle'
            name='Angle change (deg)'; title=sprintf('SM %d minus SM %d, relative to prefault separation',c.pair);
            yl=[-360 1440]; yt=-360:360:1440;
            if c.bus==2, yl=[-200 600]; yt=-200:200:600; end
        case 'speed'
            name='Speed difference (Hz)'; title=sprintf('SM %d minus SM %d, electrical rotor speed',c.pair);
            yl=[-2 5]; yt=-2:5;
            if c.bus==2, yl=[-1.5 2]; yt=-1.5:.5:2; end
        case 'site'
            name='Grid demand (MW)'; title='Data center at bus 18, UPS and auxiliaries';
            yl=[0 200]; yt=0:50:200;
        case 'local'
            name='Voltage (p.u.)'; title='Bus 18 voltage magnitude';
            yl=[.2 1.2]; yt=.2:.2:1.2;
    end
    [yl,yt]=fit([d(1).(key);d(2).(key)],yl,yt);
    label(b,277,31,title,10.5,'center');
    ax=panel(f,[62 44 431 140],c.focus,c.fast,yl,yt,name,true);
    mark(ax,c.time); curves(ax,c,d,key);
    saveVector(f,c.dir,file);
end

function siteFigure(c,d)
    f=canvas(c,394); cleanup=onCleanup(@() close(f));
    fields={'site','ups','ibat','mode'};
    names={'Site (MW)','UPS (MW)','Current (p.u.)','UPS mode'};
    lim={[-8 191],[-8 164],[-1 .08],[-.3 3.3]};
    ticks={0:80:160,0:70:140,[-.8 -.4 0],[0 1 3]};
    for i=1:4
        key=fields{i};
        [yl,yt]=fit([d(1).(key);d(2).(key)],lim{i},ticks{i});
        ax=stacked(f,c,i,4,names{i},yl,yt);
        if i==4
            if any([d(1).mode;d(2).mode]==2)
                set(ax,'YTick',0:3,'YTickLabel',{'Online','Backup','Bypass','Recovery'});
            else
                set(ax,'YTickLabel',{'Online','Backup','Recovery'});
            end
        end
        mark(ax,c.time); curves(ax,c,d,key);
    end
    saveVector(f,c.dir,'dc_response.pdf');
end

function voltageFigure(c,d)
    f=canvas(c,295); cleanup=onCleanup(@() close(f));
    buses=[c.bus 18 c.pair(1)];
    for i=1:3
        for k=1:2, d(k).v=d(k).volts(:,i); end
        [yl,yt]=fit([d(1).v;d(2).v],[0 1.25],0:.4:1.2);
        ax=stacked(f,c,i,3,sprintf('Bus %d (p.u.)',buses(i)),yl,yt);
        mark(ax,c.time); curves(ax,c,d,'v');
    end
    saveVector(f,c.dir,'bus_voltages.pdf');
end

function shade(ax,x,v)
    fill(ax,[x;flipud(x)],[v(:,1);flipud(v(:,2))],[.90 .945 .98], ...
        'EdgeColor',[.45 .65 .82],'LineWidth',.7);
end

function [t,y]=stepValues(t,y,xl)
% Keep the held value either side of each jump, including the window edges.
    a=find(t<=xl(1),1,'last'); b=find(t>=xl(2),1);
    if isempty(a), a=1; end
    if isempty(b), b=numel(t); end
    t=t(a:b); y=y(a:b,:);
    j=find(any(diff(y,1,1)~=0,2))+1;
    t=[t(1);kron(t(j),[1;1]);t(end)];
    y=y([1;reshape([j-1 j].',[],1);size(y,1)],:);
end

function meter(ax,c,d,k)
    [x,v]=stepValues(d.tick,d.limits,c.xl);
    shade(ax,x,v);
    [x,v]=stepValues(d.tick,d.meter,c.xl);
    stroke(ax,x,v,c,k);
    times=d.events(d.events(:,2)==1,1);
    for t=times.'
        [~,ix]=min(abs(d.tick-t));
        plot(ax,t,d.meter(ix),'v','MarkerSize',4,'Color',c.colors(k,:),'MarkerFaceColor',c.colors(k,:));
    end
end

function timer(ax,c,d)
    for k=1:2
        u=d(k); [t,y]=stepValues(u.tick,u.timer,c.xl);
        stroke(ax,t,y,c,k);
        times=u.events(u.events(:,2)==3,1);
        for stamp=times.'
            [~,j]=min(abs(u.tick-stamp));
            plot(ax,stamp,u.timer(j),'o','MarkerSize',3.5,'MarkerFaceColor',c.colors(k,:), ...
                'Color',c.colors(k,:));
        end
    end
end

function bandPanel(ax,c,d)
    if ~isempty(c.band), shade(ax,c.xl(:),repmat(c.band(:).',2,1)); end
    for k=1:2
        [x,v]=stepValues(d(k).tick,d(k).meter,c.xl);
        stroke(ax,x,v,c,k);
    end
end

function relayFigure(c,d)
    f=canvas(c,316); cleanup=onCleanup(@() close(f));
    lim=[0 1.37]; ticks=0:.4:1.2;
    if c.bus==3 && ~isempty(c.band)
        ax=stacked(f,c,1,3,'B VRT (p.u.)',lim,ticks);
        meter(ax,c,d(2),2);
        ax=stacked(f,c,2,3,'RMS (p.u.)',lim,ticks); bandPanel(ax,c,d);
        text(ax,.97,.18,'Shading shows the B return band','Units','normalized', ...
            'HorizontalAlignment','right','FontSize',9.5);
    else
        % Each voltage history has its own active limits, even for a
        % shared envelope. Only the bottom panel compares the timers.
        for k=1:2
            name=sprintf('%s VRT (p.u.)',c.legend{k}(1));
            ax=stacked(f,c,k,3,name,lim,ticks); meter(ax,c,d(k),k);
        end
    end
    m=max([d.delay]);
    ax=stacked(f,c,3,3,'Timer (ms)',[-.06 1.12]*m,[0 .5 1]*m);
    timer(ax,c,d);
    saveVector(f,c.dir,'vrt_timer.pdf');
end

function firstReturn(c,d)
    f=canvas(c,249); cleanup=onCleanup(@() close(f));
    c.xl=d(1).fault(1)+[.2 2]; c.xt=c.xl(1):.2:c.xl(2);
    ax=stacked(f,c,1,2,'RMS (p.u.)',[.30 1.18],[.4 .6 .8 .95 1.05]);
    bandPanel(ax,c,d);
    text(ax,.97,.17,'Shaded band applies to B only','Units','normalized', ...
        'HorizontalAlignment','right','FontSize',10);
    ax=stacked(f,c,2,2,'Timer (ms)',[-10 224],[0 100 200]); timer(ax,c,d);
    for k=1:2
        ix=find(d(k).events(:,2)==3,1);
        if isempty(ix), continue; end
        t=d(k).events(ix,1);
        if t<=c.xl(1) || t>=c.xl(2), continue; end
        side='left'; direction=1;
        if t>mean(c.xl), side='right'; direction=-1; end
        text(ax,t+direction*.045,181,sprintf('%s  %.3f s',char(64+k),t), ...
            'HorizontalAlignment',side,'FontSize',10);
    end
    saveVector(f,c.dir,'return_window.pdf');
end

function recovery(c,d)
    f=canvas(c,202,2); cleanup=onCleanup(@() close(f));
    ax=panel(f,[62 27 431 141],c.xl,c.xt,[0 max(200,max(d.site)+5)],0:50:max(200,max(d.site)), ...
        'Grid demand (MW)',true);
    ev=d.events; active=false;
    for i=1:size(ev,1)
        if ev(i,2)==1 && i<size(ev,1)
            x=ev(i:i+1,1); y=get(ax,'YLim');
            fill(ax,x([1 1 2 2]),y([1 2 2 1]),[.94 .94 .94],'EdgeColor','none');
            active=true;
        end
        mark(ax,ev(i,1));
    end
    if active
        text(ax,.50,.91,'Gray shading indicates battery backup','Units','normalized', ...
            'HorizontalAlignment','center','FontSize',9.5);
    end
    [x,y]=signal(d,'site'); stroke(ax,x,y,c,2);
    saveVector(f,c.dir,'recovery.pdf');
end

function machineFigure(c,d)
    assert(numel(d(1).ids)==8,'This figure requires the eight SMs of the benchmark.');
    [f,b]=canvas(c,550); cleanup=onCleanup(@() close(f));
    label(b,165,34,'COI-relative angle change (degrees)',10.5,'center');
    label(b,391,34,'Electrical rotor speed (Hz)',10.5,'center');
    for i=1:8
        top=50+(i-1)*60;
        label(b,2,top+22,sprintf('SM %d',d(1).ids(i)),9.5,'left');
        for j=1:2
            if j==1, field='angles'; else, field='freqs'; end
            y=[];
            for k=1:2
                inside=d(k).t>=c.xl(1) & d(k).t<=c.xl(2);
                y=[y;d(k).(field)(inside,i)]; %#ok<AGROW>
            end
            [yl,yt]=fit(y,[],[]);
            if numel(yt)>4, yt=yt(1:2:end); end
            ax=panel(f,[66+230*(j-1) top 189 46],c.xl,c.xt,yl,yt,'',i==8);
            mark(ax,c.time);
            for k=1:2
                stroke(ax,d(k).t,d(k).(field)(:,i),c,k);
            end
        end
    end
    saveVector(f,c.dir,'sm_individual.pdf');
end

function saveVector(f,folder,file)
    dest=fullfile(folder,file);
    if exist('OCTAVE_VERSION','builtin')
        set(0,'CurrentFigure',f);
        dim=get(f,'PaperSize');
        term=sprintf('pdfcairo font "Times New Roman,20" dashlength 0.65 size %.8fin,%.8fin',dim);
        drawnow(term,dest);
    else
        print(f,dest,'-dpdf','-vector');
    end
end

function restoreCurrent(f)
    if ~isempty(f) && isgraphics(f), set(0,'CurrentFigure',f); end
end
