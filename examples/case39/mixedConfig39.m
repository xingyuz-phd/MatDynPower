function c=mixedConfig39(policy)
%MIXEDCONFIG39 Mixed 39-bus system with the Bus 2 fault.
% The first letter selects the envelope, the second the return criterion.
    if nargin<1, policy='AA'; end
    policy=upper(char(policy));
    assert(ismember(policy,{'AA','AB','BA','BB'}),'Use AA, AB, BA or BB.');
    data=fullfile(fileparts(mfilename('fullpath')),'data');
    c.raw=fullfile(data,'IEEE39bus_original_Modified_v34.raw');
    c.dyr=fullfile(data,'IEEE39bus_original_Modified5_only_TGOV1.dyr');
    c.event='fault'; c.faultBus=2; c.faultOhms=.1i;
    c.on=10; c.off=c.on+.231; c.stop=32;
    c.f0=60; c.dt=.0005; c.stride=10; % default descriptor output spacing is 5 ms
    c.site.bus=18; c.site.id='1';
    c.site.staticMW=30; c.site.staticMvar=30;
    c.site.modeSchedule=[]; % optional [seconds,mode] override
    c.work=struct('start',.8,'base',.8,'rampAt',2,'rampTime',.5, ...
        'waveAt',Inf,'frequency',.5,'duty',.7,'amplitude',.4);
    c=pnnl39.vrtPolicy(c,policy(1),policy(2));
    gfl=devices.gfl(); gfm=devices.gfm();
    c.ibr(1)=struct('bus',35,'kind','GFL','p',gfl.parameters(c.f0));
    c.ibr(2)=struct('bus',38,'kind','GFM','p',gfm.parameters(c.f0));
    % One common tuning for every policy. The source device defaults
    % remain available from def.parameters(). No change to Imax or current PI.
    c.ibr(1).p.Kp_P=.4; c.ibr(1).p.Kp_Q=.4;
    c.ibr(1).p.Ki_P=5; c.ibr(1).p.Ki_Q=5; c.ibr(1).p.fbw_pll=8;
    c.ibr(2).p.D=40; c.ibr(2).p.Kq=.10; c.ibr(2).p.fbw_v=80;
end
