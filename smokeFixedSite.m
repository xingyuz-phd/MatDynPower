function smokeFixedSite()
% Reopen the saved site example and compare its grid and PCC trajectories.
    setupMatDynPower();
    folder=fullfile(pwd,'smoke-models');
    file=fullfile(folder,'DataCenterBusFault.slx');
    mdl='DataCenterBusFault';
    load_system(file);
    cleanup=onCleanup(@() close_system(mdl,0)); %#ok<NASGU>
    out=sim(mdl);
    c=pnnl39.config('matched');
    c.site.relay=[]; c.site.modeSchedule=[];
    c.faultBus=16; c.faultOhms=0.1i; c.on=.10; c.off=.15; c.stop=.35;
    [model,study]=makeCase39(c);
    a=mdp.assemble(model);
    times=[0;.095;.105;.125;.145;.155;.20;.25;.35];
    reference=mdp.simulate(model,times);
    site=study.siteIndex;
    b18=find(model.busIDs==18); b16=find(model.busIDs==16);
    z=out.yout.getElement(1).Values; iRI=out.yout.getElement(2).Values;
    t=z.Time(:);
    state=reshape(z.Data,numel(t),[]);
    currentRI=reshape(iRI.Data,numel(t),[]);
    idx=zeros(size(times));
    for k=1:numel(times)
        hit=find(abs(t-times(k))<1e-9,1,'last');
        assert(~isempty(hit),'Missing requested site output time %.8g.',times(k));
        idx(k)=hit;
    end
    volts=complex(state(idx,a.vr),state(idx,a.vi));
    np=cellfun(@numel,a.ports);
    column=sum(np(1:site-1))+1;
    I=complex(currentRI(idx,column),currentRI(idx,sum(np)+column));
    P=-model.systemMVA*real(volts(:,b18).*conj(I));
    Pref=-model.systemMVA*real(reference.V(:,b18).*conj(reference.devices{site}.current(:,1)));
    V16=abs(volts(:,b16)); V18=abs(volts(:,b18));
    vErr=max(abs(volts-reference.V),[],'all');
    pErr=max(abs(P-Pref));
    fprintf('Site start %.6g MW; Bus 16 [before, during, after] = [%.6g %.6g %.6g] pu.\n',P(1),V16(1),V16(4),V16(6));
    fprintf('Site worst sampled differences: grid voltages %.6g pu; terminal load %.6g MW.\n',vErr,pErr);
    sampled=table(times,V16,abs(reference.V(:,b16)),V18,abs(reference.V(:,b18)),P,Pref, ...
        'VariableNames',{'t_s','V16_SL_pu','V16_MAT_pu','V18_SL_pu','V18_MAT_pu','Psite_SL_MW','Psite_MAT_MW'});
    disp(sampled);
    writetable(sampled,fullfile(folder,'site-samples.csv'));
    assert(all(isfinite(P)) && P(1)>1,'Unexpected data-center terminal power.');
    assert(V16(4)<.1*V16(1) && V16(6)>.4*V16(1),'Fault response missing.');
    assert(vErr<3e-3 && pErr<1,'Unexpected difference between backends.');
    fig=figure('Visible','off');
    closeFig=onCleanup(@() close(fig)); %#ok<NASGU>
    ax=axes('Parent',fig);
    [~,G]=mdp.plotNetwork(model,ax);
    assert(numnodes(G)==numel(model.busIDs)+numel(model.devices));
    assert(nnz(G.Edges.Kind=="line")==34 && nnz(G.Edges.Kind=="transformer")==12);
    assert(nnz(G.Nodes.Kind=="dataCenter")==1);
end
