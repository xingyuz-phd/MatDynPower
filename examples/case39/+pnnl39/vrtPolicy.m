function c = vrtPolicy(c,envelopeID,reconnectID)
%VRTPOLICY Select independent UPS envelope and reconnection settings.
% c = pnnl39.vrtPolicy(mixedConfig39(),'A','B');
% A uses the synchronized relay defaults. Select the
% presets before editing c.site.relay for parameter sweeps. Times are
% seconds and voltage magnitudes use the local positive-sequence pu base.
% The routine resets only the relay. An explicit site.modeSchedule, if
% present, retains its original precedence over automatic supervision.
    envelopeID=validatestring(envelopeID,{'A','B'});
    reconnectID=validatestring(reconnectID,{'A','B'});
    dc=devices.dataCenter();
    r=dc.syncedRelay();
    if strcmp(envelopeID,'B')
        r.low=[0 0.35; 0.15 0.35; 0.5 0.50; 1.5 0.70; 2 0.90];
    end
    r.reconnectBand=[];           % A: no voltage gate after request clears
    if strcmp(reconnectID,'B')
        r.reconnectBand=[0.95 1.05];
        r.reconnect=2;            % uninterrupted dwell in the return band
    end
    c.site.relay=r;
    c.policy=[envelopeID reconnectID];
end
