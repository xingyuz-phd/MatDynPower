function [netlu,h] = switchNetwork(s,on,fb,z)
    netlu = case39legacy.factor(s.Ydyn,s.sys,on,fb,z);
    h=[];
    if s.enabled
        e=zeros(numel(s.V0),1); e(s.k)=1;
        h=netlu.U\(netlu.L\e(netlu.p));
    end
end
