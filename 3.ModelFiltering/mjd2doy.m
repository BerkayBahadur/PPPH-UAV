function [doy,ndays] = mjd2doy(mjd,frac)
% MJD2DOY  Day of year of a modified Julian date.
%
%   [doy,ndays] = mjd2doy(mjd)        integer day of year (1 = 1 January)
%   [doy,ndays] = mjd2doy(mjd,true)   plus the fraction of the day
%
% ndays: number of days of that year (365 or 366)
%
% This file is part of PPPH-UAV (GNU General Public License v3).

if nargin < 2, frac = false; end
d = floor(mjd);
% Gregorian calendar date of the day d (MJD 0 = 1858-11-17)
y = floor((d + 678940.75)/365.2425) + 1;         % first estimate of the year
while d < jan1(y), y = y - 1; end
while d >= jan1(y+1), y = y + 1; end
doy = d - jan1(y) + 1;
ndays = jan1(y+1) - jan1(y);
if frac, doy = doy + (mjd - d); end
end

function m = jan1(y)
% MJD of 1 January of the Gregorian year y
a = y - 1;
m = 365*a + floor(a/4) - floor(a/100) + floor(a/400) - 678575;
end
