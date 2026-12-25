function dxyz = c_oload(otl, mjd, r_xyz)
% C_OLOAD  Ocean tide loading displacement of the station (ECEF, m) from
% the 11 main constituents of a BLQ record (IERS Conventions 2010, ch. 7.1.2,
% astronomical arguments as in the IERS ARG routine; nodal corrections are
% neglected, < 1 mm in most places).
%   otl   : from r_blq (amp/pha 3x11: radial, west, south)
%   mjd   : modified Julian date (UTC or GPS time; the difference is
%           negligible here)
%   r_xyz : approximate station position (ECEF, m)

dxyz = zeros(3,1);
if isempty(otl), return, end

% angular speed (rad/s) and Doodson-type multipliers of H0, S0, P0, and the
% constant phase (cycles), for M2 S2 N2 K2 K1 O1 P1 Q1 Mf Mm Ssa
args = [1.40519e-4  2 -2  0  0.00
        1.45444e-4  0  0  0  0.00
        1.37880e-4  2 -3  1  0.00
        1.45842e-4  2  0  0  0.00
        0.72921e-4  1  0  0  0.25
        0.67598e-4  1 -2  0 -0.25
        0.72523e-4 -1  0  0 -0.25
        0.64959e-4  1 -3  1 -0.25
        0.53234e-5  0  2  0  0.00
        0.26392e-5  0  1 -1  0.00
        0.03982e-5  2  0  0  0.00];

d0   = floor(mjd);
fday = (mjd - d0)*86400;               % seconds of the day
days = d0 - 42413 + 1;                 % days since 1975-01-01 (MJD 42413), +1
t  = (27392.500528 + 1.000000035*days)/36525;
t2 = t^2; t3 = t^3;
H0 = (279.69668 + 36000.768930485*t + 3.03e-4*t2)*pi/180;
S0 = (270.434358 + 481267.88314137*t - 0.001133*t2 + 1.9e-6*t3)*pi/180;
P0 = (334.329653 + 4069.0340329577*t - 0.010325*t2 - 1.2e-5*t3)*pi/180;

dp = zeros(3,1);                       % radial, west, south
for k=1:11
    ang = args(k,1)*fday + args(k,2)*H0 + args(k,3)*S0 + args(k,4)*P0 + args(k,5)*2*pi;
    dp = dp + otl.amp(:,k).*cos(ang - otl.pha(:,k)*pi/180);
end
denu = [-dp(2); -dp(3); dp(1)];        % east, north, up

lat = atan2(r_xyz(3), hypot(r_xyz(1),r_xyz(2)));
lon = atan2(r_xyz(2), r_xyz(1));
E = [-sin(lon); cos(lon); 0];
N = [-sin(lat)*cos(lon); -sin(lat)*sin(lon); cos(lat)];
U = [ cos(lat)*cos(lon);  cos(lat)*sin(lon); sin(lat)];
dxyz = [E N U]*denu;
end
