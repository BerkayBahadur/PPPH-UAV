function [p,T,dT,Tm,e,ah,aw,la,undu] = t_gpt3(mjd,lat,lon,hell,G,static)
% T_GPT3  Empirical meteorological parameters and mapping-function
% coefficients of the GPT3 model (5 x 5 degree grid).
%
%   [p,T,dT,Tm,e,ah,aw,la,undu] = t_gpt3(mjd,lat,lon,hell,G)
%   ... = t_gpt3(...,static)   static = 1: mean values, no seasonal terms
%
% mjd    modified Julian date (scalar)
% lat    ellipsoidal latitude (rad), lon longitude (rad), hell ellipsoidal
%        height (m); vectors of the same length
% G      GPT3 grid (cell array gpt3_grid of gpt3_5.mat): latitude,
%        longitude, pressure (Pa), temperature (K), specific humidity
%        (kg/kg), temperature lapse rate (K/m), geoid undulation (m),
%        orthometric grid height (m), ah, aw, water vapour decrease factor,
%        mean temperature Tm (K), gradients; each varying parameter with
%        the columns A0 A1 B1 A2 B2 (mean, annual and semi-annual terms)
%
% p      pressure (hPa)             T   temperature (deg C)
% dT     temperature lapse rate (deg/km)
% Tm     water-vapour weighted mean temperature (K)
% e      water vapour pressure (hPa)
% ah,aw  hydrostatic and wet mapping-function coefficients (VMF3, zero
%        height for ah)
% la     water vapour decrease factor
% undu   geoid undulation (m)
%
% Each value is the bilinear interpolation of the four surrounding grid
% points (nearest point within 2.5 deg of a pole) after the reduction of
% every point to the station height: temperature with the lapse rate,
% pressure with an exponential law using the virtual temperature and the
% water vapour pressure with the decrease factor (Askne and Nordius 1987).
%
% Reference: Landskron D, Boehm J (2018) VMF3/GPT3: refined discrete and
% empirical troposphere mapping functions. J Geod 92:349-360
%
% This file is part of PPPH-UAV (GNU General Public License v3). The grid
% data are provided by TU Wien (https://vmf.geo.tuwien.ac.at).

if nargin < 6 || isempty(static), static = 0; end
gm  = 9.80665;          % mean gravity (m/s^2)
Md  = 28.965e-3;        % molar mass of dry air (kg/mol)
Rg  = 8.3143;           % universal gas constant (J/K/mol)

% seasonal factors (day of year with fraction, period 365.25 days)
if static
    sf = [1; 0; 0; 0; 0];
else
    w = 2*pi*mjd2doy(mjd,true)/365.25;
    sf = [1; cos(w); sin(w); cos(2*w); sin(2*w)];
end

n = numel(lat);
[p,T,dT,Tm,e,ah,aw,la,undu] = deal(zeros(n,1));
for k = 1:n
    [ix,wt] = cell_points(lat(k),lon(k));
    u   = G{7}(ix);                      % geoid undulation
    Hs  = G{8}(ix);                      % grid height
    p0  = G{3}(ix,:)*sf;                 % Pa
    T0  = G{4}(ix,:)*sf;                 % K
    Q   = G{5}(ix,:)*sf;
    dTk = G{6}(ix,:)*sf;                 % K/m
    lak = G{11}(ix,:)*sf;
    dh  = (hell(k) - u) - Hs;            % station height above the grid height
    Tk  = T0 + dTk.*dh - 273.15;
    Tv  = T0.*(1 + 0.6077*Q);            % virtual temperature
    pk  = p0.*exp(-gm*Md./(Rg*Tv).*dh)/100;
    e0  = Q.*p0./(0.622 + 0.378*Q)/100;  % water vapour pressure at the grid
    ek  = e0.*(100*pk./p0).^(lak + 1);

    p(k)    = wt*pk;
    T(k)    = wt*Tk;
    dT(k)   = wt*dTk*1000;
    e(k)    = wt*ek;
    ah(k)   = wt*(G{9}(ix,:)*sf);
    aw(k)   = wt*(G{10}(ix,:)*sf);
    la(k)   = wt*lak;
    Tm(k)   = wt*(G{12}(ix,:)*sf);
    undu(k) = wt*u;
end
end

% ---------------------------------------------------------------------
function [ix,wt] = cell_points(lat,lon)
% grid rows and bilinear weights; the grid points are the centres of the
% 5 x 5 deg cells (polar distance 2.5..177.5, longitude 2.5..357.5 deg),
% row = (ipd-1)*72 + ilo
pd = 90 - lat*180/pi;                    % polar distance (deg)
lo = mod(lon*180/pi,360);                % longitude 0..360 (deg)
ipd = floor((pd + 5)/5);
ilo = floor((lo + 5)/5);
fpd = (pd - (5*ipd - 2.5))/5;            % offsets from the nearest point
flo = (lo - (5*ilo - 2.5))/5;
ipd = min(ipd,36);
ilo = wrap(ilo);
if pd <= 2.5 || pd >= 177.5              % near a pole: nearest point
    ix = (ipd-1)*72 + ilo; wt = 1;
    return
end
ipd2 = ipd + sign(fpd);
ilo2 = wrap(ilo + sign(flo));
ix = [(ipd-1)*72+ilo; (ipd2-1)*72+ilo; (ipd-1)*72+ilo2; (ipd2-1)*72+ilo2];
a = abs(fpd); b = abs(flo);
wt = [(1-a)*(1-b), a*(1-b), (1-a)*b, a*b];
end

function i = wrap(i)
if i > 72, i = 1; elseif i < 1, i = 72; end
end
