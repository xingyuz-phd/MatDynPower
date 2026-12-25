function c = config(name,relayVersion)
% All quantities use MW, MVAr, kV, Hz, seconds, or explicitly marked pu.
    if nargin==0, name='matched'; end
    if nargin<2, relayVersion='synced'; end
    relayVersion=validatestring(relayVersion,{'synced','legacy'});
    root = fileparts(fileparts(mfilename('fullpath')));
    c.name = char(name);
    c.raw = fullfile(root,'data','IEEE39bus_original_Modified_v34.raw');
    c.dyr = fullfile(root,'data','IEEE39bus_original_Modified5_only_TGOV1.dyr');
    c.event = 'fault'; % 'fault', 'trip' or 'none'
    c.faultBus = 16; c.faultOhms = 0.1i; % supplied MATLAB impedance in ohms
    c.tripBus = 32;
    c.on = 10; c.off = 10.1; c.stop = 30;
    c.dt = 0.0005; c.stride = 10;
    c.site.bus = 18; c.site.id = '1';
    c.site.staticMW = 30; c.site.staticMvar = 30;
    c.site.fullMW = 200;
    c.site.modeSchedule = []; % [time,modeCode]; 0 online, 1 backup, 2 bypass
    if strcmp(relayVersion,'legacy')
        c.site.relay = struct('enable',5,'delay',0.05,'reconnect',5, ...
        'low',[0 0.5; 0.5 0.5; 1.5 0.7; 2 0.9], ...
        'high',[0 1.3; 1 1.2; 2 1.1],'band',[0.9 1.1]);
    else
        dc=devices.dataCenter();
        c.site.relay=dc.syncedRelay();
    end
    c.work = struct('start',0.8,'base',0.8,'rampAt',2,'rampTime',0.5, ...
        'waveAt',20,'frequency',0.5,'duty',0.7,'amplitude',0.4);
    switch c.name
        case 'baseline'
            c.event = 'trip'; c.on = 5; c.off = 5.1; c.stop = 50;
            c.dt = 0.004166; c.stride = 4;
        case 'matched'
            % Replace the RAW record at its original operating point.
        case 'emt'
            c.work.start = 0.1; % 200 MW at u=1 and reference voltage
        case 'nameplate'
            c.work.start = 0.1; c.site.nameplateMVA = 90;
        otherwise
            error('case39:Name','Use baseline, matched, emt or nameplate.');
    end
end
