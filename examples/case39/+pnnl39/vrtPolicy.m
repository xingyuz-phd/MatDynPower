function c = vrtPolicy(c,envelopeID,reconnectID)
%VRTPOLICY Select independent UPS envelope and reconnection settings.
% c = pnnl39.vrtPolicy(pnnl39.config('matched'),'A','B');
% A is the original matched relay. B is a study setting. Select the
% presets before editing c.site.relay for parameter sweeps. Times are
% seconds and voltage magnitudes use the local positive-sequence pu base.
% The routine resets only the relay. An explicit site.modeSchedule, if
% present, retains its original precedence over automatic supervision.
    envelopeID=validatestring(envelopeID,{'A','B'});
    reconnectID=validatestring(reconnectID,{'A','B'});
    legacy=~isfield(c.site.relay,'detector');
    original=pnnl39.config('matched');
    if legacy, original=pnnl39.config('matched','legacy'); end
    r=original.site.relay;
    % Only the historical linear relay truncates the time lookups.
    if legacy, r.envelopeMaxTime=[1 1.5]; end
    if strcmp(envelopeID,'B')
        r.low=[0 0.35; 0.15 0.35; 0.5 0.50; 1.5 0.70; 2 0.90];
        if legacy, r.envelopeMaxTime(1)=Inf; end
    end
    r.reconnectBand=[];           % A: no voltage gate after request clears
    if strcmp(reconnectID,'B')
        r.reconnectBand=[0.95 1.05];
        r.reconnect=2;            % uninterrupted dwell in the return band
    end
    c.site.relay=r;
end
