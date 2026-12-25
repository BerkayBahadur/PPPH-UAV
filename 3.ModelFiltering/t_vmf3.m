function [mfh,mfw] = t_vmf3(ah,aw,mjd,lat,lon,hell,el)
% T_VMF3  Hydrostatic and wet Vienna Mapping Functions 3 (VMF3) with the
% empirical b and c coefficients.
%
%   [mfh,mfw] = t_vmf3(ah,aw,mjd,lat,lon,hell,el)
%
% ah, aw   hydrostatic (zero height) and wet a coefficients, e.g. of GPT3
% mjd      modified Julian date
% lat,lon  ellipsoidal latitude and longitude (rad), hell height (m)
% el       elevation angle(s) (rad)
%
% The b and c coefficients are spherical-harmonic expansions (degree and
% order 12) with mean, annual and semi-annual terms (data file
% vmf3_coef.mat). The mapping functions have the continued-fraction form
% of Marini (1972); the hydrostatic one gets the height correction of
% Niell (1996).
%
% References:
%   Landskron D, Boehm J (2018) VMF3/GPT3: refined discrete and empirical
%     troposphere mapping functions. J Geod 92:349-360
%   Niell AE (1996) Global mapping functions for the atmosphere delay at
%     radio wavelengths. J Geophys Res 101(B2):3227-3246
%
% This file is part of PPPH-UAV (GNU General Public License v3). The
% coefficients are provided by TU Wien (https://vmf.geo.tuwien.ac.at).

persistent C key bc
if isempty(C)
    S = load('vmf3_coef.mat'); C = S.vmf3;
end

[doy,nd] = mjd2doy(mjd,false);           % integer day of year, days of the year
k = [lat lon doy nd];
if ~isequal(k,key)                       % b and c depend on place and day only
    [v,w] = legendre_vw(lat,lon,12);
    t = 2*pi*doy/nd;
    sf = [1; cos(t); sin(t); cos(2*t); sin(2*t)];
    f = @(c) (v'*C.anm.(c) + w'*C.bnm.(c))*sf;
    bc = [f('bh') f('bw') f('ch') f('cw')];
    key = k;
end

s = sin(el);
mfh = marini(ah,bc(1),bc(3),s);
mfw = marini(aw,bc(2),bc(4),s);

% hydrostatic height correction (Niell 1996)
dm = 1./s - marini(2.53e-5,5.49e-3,1.14e-3,s);
mfh = mfh + dm*hell/1000;
end

% ---------------------------------------------------------------------
function m = marini(a,b,c,s)
m = (1 + a/(1 + b/(1 + c))) ./ (s + a./(s + b./(s + c)));
end

function [v,w] = legendre_vw(lat,lon,nmax)
% unnormalized associated Legendre functions times cos(m*lon) (v) and
% sin(m*lon) (w), by the standard recursions in the unit vector
% (x,y,z); returned in the order n = 0..nmax, m = 0..n
x = cos(lat)*cos(lon); y = cos(lat)*sin(lon); z = sin(lat);
V = zeros(nmax+1); W = zeros(nmax+1);
V(1,1) = 1;
V(2,1) = z;
for n = 2:nmax
    V(n+1,1) = ((2*n-1)*z*V(n,1) - (n-1)*V(n-1,1))/n;
end
for m = 1:nmax
    V(m+1,m+1) = (2*m-1)*(x*V(m,m) - y*W(m,m));
    W(m+1,m+1) = (2*m-1)*(x*W(m,m) + y*V(m,m));
    if m < nmax
        V(m+2,m+1) = (2*m+1)*z*V(m+1,m+1);
        W(m+2,m+1) = (2*m+1)*z*W(m+1,m+1);
    end
    for n = m+2:nmax
        V(n+1,m+1) = ((2*n-1)*z*V(n,m+1) - (n+m-1)*V(n-1,m+1))/(n-m);
        W(n+1,m+1) = ((2*n-1)*z*W(n,m+1) - (n+m-1)*W(n-1,m+1))/(n-m);
    end
end
msk = tril(true(nmax+1));
Vt = V'; Wt = W';                         % row n -> column for (n,m) order
v = Vt(msk'); w = Wt(msk');
end
