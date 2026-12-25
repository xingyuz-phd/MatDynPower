function c = systemConfig(study,variant)
%SYSTEMCONFIG One matched 39-bus operating point and three VRT studies.
% Call systemConfig('voltageBand','A') or systemConfig('voltageBand','B').
% For envelope, AA/AB/BA/BB select envelope and return rules separately.
% The two return studies open line 3-4 at fault clearing. The Bus 2
% envelope study clears the fault without opening a line.
    setupMatDynPower();
    if nargin<1, study='voltageBand'; end
    if nargin<2, variant='A'; end
    study=validatestring(study,{'voltageBand','reconnectionDelay','envelope'});
    variant=upper(char(variant));
    if strcmp(study,'envelope')
        if ismember(variant,{'A','B'}), variant=[variant variant]; end
        assert(ismember(variant,{'AA','AB','BA','BB'}),'Use AA, AB, BA or BB.');
        c=mixedConfig39(variant);
        return
    end
    assert(ismember(variant,{'A','B'}),'Use A or B for a return study.');
    c=mixedConfig39('AA');
    c.faultBus=3; c.faultOhms=7i; c.off=c.on+.26660;
    c.openLine=[3 4];
    c.site.relay.reconnect=.2;
    if strcmp(variant,'B')
        if strcmp(study,'voltageBand')
            c.site.relay.reconnectBand=[.95 1.05];
        else
            c.site.relay.reconnect=2;
        end
    end
end
