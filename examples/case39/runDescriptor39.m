function [r,study] = runDescriptor39(c,times,options)
%RUNDESCRIPTOR39 Run the example via the assembled DAE, then report study channels.
% r=runDescriptor39('matched'); plotCase39(r)
% [m,s]=makeCase39('matched'); raw=mdp.simulate(m,[0;.1;1],struct());
    if nargin<1, c='matched'; end
    [m,study]=makeCase39(c); c=study.config;
    if nargin<2 || isempty(times)
        outputStep=c.dt*c.stride;
        validateattributes(outputStep,{'numeric'},{'scalar','positive','finite'});
        times=unique([0:outputStep:c.stop,c.stop,[m.events.time]]).';
    end
    if isempty(times) || times(1)~=0 || times(end)>c.stop+1e-10
        error('case39:Times','Example output times must start at zero and end within the configured study.');
    end
    if nargin<3, options=struct; end
    r=mdp.simulate(m,times,options);
    r=pnnl39.channels(r,study);
end
