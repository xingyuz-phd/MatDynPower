function c=mixedConfig39(policy,relayVersion)
%MIXEDCONFIG39 Reusable mixed preset, first letter is envelope, second is return.
    if nargin<1, policy='AA'; end
    if nargin<2, relayVersion='synced'; end
    policy=upper(char(policy)); assert(numel(policy)==2,'Two policy IDs required.');
    c=pnnl39.config('matched',relayVersion);
    c=pnnl39.vrtPolicy(c,policy(1),policy(2));
    c.policy=policy; c.site.modeSchedule=[]; c.work.waveAt=Inf; c.f0=60;
    gfl=devices.gfl(); gfm=devices.gfm();
    c.ibr(1)=struct('bus',35,'kind','GFL','p',gfl.parameters(60));
    c.ibr(2)=struct('bus',38,'kind','GFM','p',gfm.parameters(60));
    % One common tuning for every policy. The source device defaults
    % remain available from def.parameters(). No change to Imax or current PI.
    c.ibr(1).p.Kp_P=.4; c.ibr(1).p.Kp_Q=.4;
    c.ibr(1).p.Ki_P=5; c.ibr(1).p.Ki_Q=5; c.ibr(1).p.fbw_pll=8;
    c.ibr(2).p.D=40; c.ibr(2).p.Kq=.10; c.ibr(2).p.fbw_v=80;
    c.faultBus=2; c.faultOhms=.1i; c.on=10; c.off=c.on+.231; c.stop=32;
end
