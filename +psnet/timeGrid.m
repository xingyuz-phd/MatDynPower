function ts = timeGrid(c,enabled)
    if ~enabled
        ts=(0:round(c.stop/c.dt))*c.dt; % same quantization as source script
        return
    end
    w=c.work;
    extra=[0 c.stop c.on c.off w.rampAt w.rampAt+w.rampTime ...
           c.site.relay.enable w.waveAt w.waveAt+0.001];
    if ~isempty(c.site.modeSchedule), extra=[extra c.site.modeSchedule(:,1).']; end
    if isfinite(w.waveAt) && w.waveAt<=c.stop
        n=0:ceil((c.stop-w.waveAt)*w.frequency);
        halfLow=(1-w.duty)/2;
        extra=[extra w.waveAt+(n+halfLow)/w.frequency ...
               w.waveAt+(n+1-halfLow)/w.frequency];
    end
    ts = sort([(0:floor(c.stop/c.dt))*c.dt extra(extra>=0 & extra<=c.stop)]);
    ts = ts([true diff(ts)>1e-11]); ts(end)=c.stop;
end
