function plotReference(r)
% Plot complex bus phasors by external identifier, plus generator and site outputs.
    figure('Name','MatDynPower 39-bus response','Color','w');
    tiledlayout(2,2);
    nexttile; k=find(r.busIDs==r.config.site.bus); plot(r.t,abs(r.V(:,k)));
    ylabel(sprintf('|V_{%d}| (pu)',r.config.site.bus)); grid on
    nexttile; plot(r.t,r.f); ylabel('Generator frequency (Hz)'); grid on
    if isfield(r,'site')
        nexttile; plot(r.t,[r.site.P,r.site.itMW,r.site.chipMW]);
        legend('Site PCC','UPS input','Chips','Location','best'); ylabel('MW'); xlabel('Time (s)'); grid on
        nexttile; yyaxis left; plot(r.t,r.site.volts(:,1)); ylabel('UPS DC voltage (pu)');
        yyaxis right; stairs(r.t,r.site.mode); yticks(0:3); yticklabels({'Online','Backup','Bypass','Recovery'});
        ylabel('UPS mode'); xlabel('Time (s)'); grid on
    else
        nexttile; plot(r.t,r.Pgen); ylabel('Generator MW'); xlabel('Time (s)'); grid on
        nexttile; plot(r.t,r.Qgen); ylabel('Generator MVAr'); xlabel('Time (s)'); grid on
    end
end
