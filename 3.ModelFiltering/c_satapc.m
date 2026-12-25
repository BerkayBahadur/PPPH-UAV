function [sapc] = c_satapc(s_xyz,r_xyz,sun_xyz,sapc,sno,band)
% C_SATAPC  Satellite antenna phase centre correction (m) for one band.
%   sapc : atx.gps/glo/gal/bds structure from r_atx
%   sno  : satellite number, band : RINEX band number
% If the band is not in the ANTEX file, the available band with the
% closest frequency is used. Returns NaN if the satellite has no entry.

band = pick_band(sapc,sno,band);
if isnan(band)
    sapc = NaN;
    return
end

l   = s_xyz - r_xyz;
los = l./norm(l);

k = (-1).*(s_xyz./(norm(s_xyz)));
rs  = sun_xyz - s_xyz;
e   = rs./(norm(rs));
j   = cross(k,e)./norm(cross(k,e));
i   = cross(j,k);
sf  = [i; j; k];

neu = sapc.neu(sno,:,band)';
rk = sf\neu;

l2 = r_xyz - s_xyz;
ls2 = l2./norm(l2);
zen = 90 - asind(dot(ls2,k));
az = mod(atan2d(dot(ls2,i),dot(ls2,j)),360);

daz = sapc.daz(sno,:);
zg  = daz(2):daz(4):daz(3);
zen = min(max(zen,zg(1)),zg(end));
if ~isempty(sapc.adp{sno,band})
    arr = sapc.adp{sno,band};
    pcv = interp2(zg,arr(:,1),arr(:,2:end),zen,az);
else
    pcv = interp1(zg,sapc.nad{sno,band},zen);
end

sapc = (dot(rk,los) + pcv)./1000;

end

function b = pick_band(sapc,sno,band)
b = band;
if ~isempty(sapc.nad{sno,band}), return, end
avail = find(~cellfun(@isempty,sapc.nad(sno,:)));
if isempty(avail)
    b = NaN; return
end
f0 = gnss_freq(sapc.sys,sno,band);
fa = arrayfun(@(x) gnss_freq(sapc.sys,sno,x),avail);
[~,m] = min(abs(fa - f0));
b = avail(m);
end
