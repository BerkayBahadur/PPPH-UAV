function [data] = c_local(data,elvang)
% C_LOCAL  Azimuth and elevation of every satellite (data.sat.lcl, deg) and
% the elevation mask (observations below elvang are removed). The a-priori
% receiver position of every epoch (data.rnx.recpos, c_apos) is used if
% available, otherwise the RINEX header position.

en = size(data.rnx.pob,1);
sn = size(data.rnx.pob,2);

if isfield(data.rnx,'recpos') && size(data.rnx.recpos,1) == en
    recs = data.rnx.recpos;
else
    recs = repmat(data.rnx.head.rec.pos(:)',en,1);
end

lcl = NaN(en,sn,2);

for i=1:en
    rec = recs(i,:);
    ls = find(data.rnx.pob(i,:) == 1);
    for k=ls
        sat = data.sat.crt(i,1:3,k);
        [az,el] = local(rec,sat,1);
        lcl(i,k,1) = az;
        lcl(i,k,2) = el;
        if el<elvang
            data.rnx.pob(i,k) = 0;
        end
    end
end

data.sat.lcl = lcl;

end
