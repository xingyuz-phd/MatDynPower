function testPlotBenchmark()
%TESTPLOTBENCHMARK Check recorded-run overviews without exporting any files.
    setupMatDynPower();
    visible=get(0,'DefaultFigureVisible');
    restore=onCleanup(@() set(0,'DefaultFigureVisible',visible));
    set(0,'DefaultFigureVisible','off');
    a=systemConfig('voltageBand','A');
    b=systemConfig('voltageBand','B');
    c=systemConfig('envelope','BB');
    a.event='none'; b.event='none'; c.event='none';
    a.stop=.05; b.stop=.10; c.stop=.075;
    q=runBenchmark({a,b,c});
    checkRuns(q(1));
    checkRuns(q(1:2));
    checkRuns(q);
    fprintf('testPlotBenchmark passed.\n');
end

function checkRuns(q)
    fig=plotBenchmark(q);
    done=onCleanup(@() close(fig));
    assert(isscalar(fig) && strcmp(get(fig,'Type'),'figure'));
    for j=1:5
        ax=findobj(fig,'Tag',sprintf('benchmark%d',j));
        assert(isscalar(ax) && strcmp(get(ax,'Box'),'on'));
        assert(strcmp(get(ax,'TickDir'),'in') && strcmp(get(ax,'GridLineStyle'),':'));
        for k=1:numel(q)
            curve=findobj(ax,'Tag',sprintf('run%d',k));
            assert(isscalar(curve));
            r=q(k).r;
            x=get(curve,'XData'); y=get(curve,'YData');
            if j==5
                z=r.site.vrtTrace;
                assert(isequal(x(:),z(:,1)) && isequal(y(:),z(:,8)));
            else
                assert(isequal(x(:),r.t(:)));
            end
            assert(abs(get(curve,'LineWidth')-1.05)<1e-10);
            name=get(curve,'DisplayName');
            assert(~isempty(strfind(name,q(k).summary.status)));
            if k==1
                assert(strcmp(get(curve,'LineStyle'),'-') && all(get(curve,'Color')==0));
                assert(~isempty(strfind(name,'200 ms, no band'))); %#ok<STREMP>
            elseif k==2
                assert(strcmp(get(curve,'LineStyle'),'--') && all(get(curve,'Color')==.55));
                assert(~isempty(strfind(name,'200 ms, 0.95-1.05 pu'))); %#ok<STREMP>
            else
                assert(~isempty(strfind(name,'BB, 2 s'))); %#ok<STREMP>
                assert(~isempty(strfind(name,'SM 32 - SM 39'))); %#ok<STREMP>
            end
        end
    end
end
