function sourceParity()
% Run the author's original script on its own input files, in a temporary folder.
% Only the event selector, stop time, and graphical output are changed in that copy.
    root=fileparts(fileparts(mfilename('fullpath')));
    folder=tempname; mkdir(folder);
    cleanup=onCleanup(@() rmdir(folder,'s')); %#ok<NASGU>
    c=case39legacy.config('baseline');
    copyfile(c.raw,folder); copyfile(c.dyr,folder);
    original=fileread(fullfile(root,'reference','IEEE39bus_main.m'));
    for kind=0:1
        src=replaceOnce(original,'clear; clc; close all;','% Isolated function workspace.');
        src=replaceOnce(src,'eventType      = 1;',sprintf('eventType      = %d;',kind));
        src=replaceOnce(src,'simEndTime     = 50.0;','simEndTime     = 5.3;');
        src=replaceOnce(src,'plot_results(tRec, EtermRec, fRec, PRec, QRec, sys.genBus, eventType);', ...
            '% Numeric channels consumed by the regression.');
        filename=fullfile(folder,sprintf('original_case_%d.m',kind));
        fid=fopen(filename,'w'); assert(fid>=0,'Cannot write temporary reference script.');
        fprintf(fid,'%s',src); fclose(fid);
        a=executeOriginal(filename);
        kinds={'fault','trip'}; c.event=kinds{kind+1}; c.stop=5.3;
        b=case39legacy.simulateReference(c);
        assert(isequal(size(a.V),size(b.V)) && max(abs(a.t-b.t))<2e-11);
        limits=[2e-9,2e-9,2e-8,2e-5,2e-5];
        actual={abs(b.V),b.Eterm,b.f,b.Pgen,b.Qgen};
        expected={a.V,a.Eterm,a.f,a.Pgen,a.Qgen};
        errors=zeros(size(limits));
        for k=1:numel(limits)
            d=abs(actual{k}-expected{k}); errors(k)=max(d(:));
        end
        fprintf('Source parity (%s): max [Vbus, Eterm, f, P, Q] = [%g %g %g %g %g].\n',c.event,errors);
        assert(all(errors<=limits),'Original script and modular channels diverged.');
    end
end

function a=executeOriginal(filename)
    run(filename)
    a=struct('t',tRec,'V',VbusRec,'Eterm',EtermRec,'f',fRec,'Pgen',PRec,'Qgen',QRec);
end

function out=replaceOnce(in,needle,value)
    assert(numel(strfind(in,needle))==1,'Original entry point changed; review the parity test.');
    out=strrep(in,needle,value);
end
