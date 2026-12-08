function runHydroAudit(out)
% Fault runs with subsets of ANDES equations expressed on the machine base.
    addpath(fullfile('examples','case39'));
    if ~isfolder(out), mkdir(out); end
    c=pnnl39.config('baseline');
    for event={'fault','trip'}
    c.event=event{1}; c.tripBus=32; c.faultBus=16; c.faultOhms=.1i; c.on=5; c.off=5.1; c.stop=30;
    t=(0:6000)'/200;
    opts=struct('RelTol',2e-7,'AbsTol',1e-9,'MaxStep',.005);
    [original,study]=makeCase39(c);
    j=find(study.genBus==30); slot=study.genIndices(j);
    for mask=[0,4,32,36,59,63]
        m=original;
        flags=logical(bitget(uint8(mask),1:6));
        for k=study.genIndices(:).'
            m.devices{k}.context.parameters.hydroAudit=flags;
        end
        r=pnnl39.channels(mdp.simulate(m,t,opts),study);
        x=r.devices{slot}.x; e=x(:,11); xc=x(:,12); g=x(:,13); q=x(:,14); dw=x(:,2);
        p=m.devices{slot}.context.parameters; gp=p.hygov{1};
        ratio=p.mbase/p.sbase; h=(q./g).^2;
        damping=gp(11)*(1+(ratio-1)*flags(4));
        pm=p.mbase*(gp(10)*h.*(q-gp(12))-damping*g.*dw);
        v2=r.V(:,r.busIDs==2); v30=r.V(:,r.busIDs==30);
        radial=p.sbase*imag(v30.*conj(v2))/(.0181*1.025);
        A=table(r.t,r.Pgen(:,j),e,xc,g,q,h,pm,r.f(:,j),radial, ...
              'VariableNames',{'time','P30','e','xc','g','q','h','pm','F30','radial'});
        writetable(A,fullfile(out,sprintf('%s-%02d.csv',c.event,mask)));
        fprintf('Completed fault run, mask %d.\n',mask);
    end
    end
end
