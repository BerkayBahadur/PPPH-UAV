function [rapc] = c_recapc(s_xyz,r_xyz,rapc,sidx,band,fhz,az,elev)
% C_RECAPC  Receiver antenna phase centre correction (m) for one band.
%   rapc : atx.rcv from r_atx
%   sidx : 1 GPS, 2 GLONASS, 3 Galileo, 4 BeiDou
%   band : RINEX band number, fhz : carrier frequency (Hz)
%   az, elev : azimuth and elevation (degrees)
% If the antenna has no calibration for this system/band, the GPS L1
% (frequencies above 1.5 GHz) or GPS L2 calibration is used. Without any
% calibration the correction is zero.

if isempty(rapc.nad{sidx,band})
    sidx = 1;
    if fhz > 1.5e9, band = 1; else, band = 2; end
    if isempty(rapc.nad{sidx,band})
        rapc = 0;
        return
    end
end

l   = r_xyz - s_xyz;
los = l./norm(l);

[elip] = xyz2plh(r_xyz,0);
lat = elip(1);
lon = elip(2);

ori = [(-sin(lon)) (-cos(lon)*sin(lat)) (cos(lon)*cos(lat));...
        (cos(lon)) (-sin(lon)*sin(lat)) (sin(lon)*cos(lat));...
               (0) (cos(lat))           (sin(lat))];

f = rapc.neu(sidx,:,band);
c = [f(2); f(1); f(3)];   % NEU -> ENU

p = ori*c;
if size(los,1)~=size(p,1)
    los = los';
end

zen = 90 - elev;
zg  = rapc.daz(2):rapc.daz(4):rapc.daz(3);
zen = min(max(zen,zg(1)),zg(end));
if ~isempty(rapc.adp{sidx,band})
    arr = rapc.adp{sidx,band};
    pcv = interp2(zg,arr(:,1),arr(:,2:end),zen,mod(az,360));
else
    pcv = interp1(zg,rapc.nad{sidx,band},zen);
end

rapc = (dot(p,los) + pcv)./1000;

end
