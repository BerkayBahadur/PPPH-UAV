function sol = write_solution(filename, data, xs, pks, fxpos, tfxl, satno, options)
% WRITE_SOLUTION  Write the PPP(-AR) solution of every epoch to a text file.
%
%   sol = write_solution(filename, data, xs, pks, fxpos, tfxl, satno, options)
%
% Inputs are the outputs of modelandfiltering (and options as returned by
% datahandling). filename = '' returns the solution without writing it.
%
% Columns: GPS week, GPS seconds of week, X Y Z (m), latitude, longitude
% (deg), ellipsoidal height (m), std north/east/up (m, float solution),
% Q (1 fixed, 2 float), number of satellites.
%
% For the fixed epochs the fixed position (fxpos) is given, otherwise the
% float position (xs). Static processing (options.ProMod = 0): the header
% also gives the final static coordinate (fixed position of the last fixed
% epoch, otherwise the float position of the last epoch).
%
% sol: struct with the same columns (fields week, sow, xyz, llh, std, q, ns)

rn  = size(xs,1);
fix = any(~isnan(tfxl(:,:,2)),2) & all(isfinite(fxpos(:,1:3)),2);
xyz = xs(:,1:3);
xyz(fix,:) = fxpos(fix,1:3);

% GPS time
y0 = data.rnx.head.time.first(1);
d0 = days(datetime(y0,1,1) - datetime(1980,1,6)) + data.rnx.head.time.doy - 1;
tg = d0*86400 + data.rnx.obs.ep(:,1);
tg(tg < tg(1) - 43200) = tg(tg < tg(1) - 43200) + 86400;
week = floor(tg/604800); sow = tg - 604800*week;

% geodetic coordinates and NEU std (float variances, rotated diagonal)
[la,lo,h] = xyz2ell(xyz(:,1),xyz(:,2),xyz(:,3));
sd = NaN(rn,3);
for i = 1:rn
    if any(isnan(pks(i,1:3))) || isnan(la(i)), continue, end
    R = [-sin(la(i))*cos(lo(i)) -sin(la(i))*sin(lo(i)) cos(la(i));
         -sin(lo(i))             cos(lo(i))             0;
          cos(la(i))*cos(lo(i))  cos(la(i))*sin(lo(i))  sin(la(i))];
    sd(i,:) = sqrt(diag(R*diag(pks(i,1:3))*R'))';
end
q = 2*ones(rn,1); q(fix) = 1;
sol = struct('week',week,'sow',sow,'xyz',xyz,'llh',[rad2deg(la) rad2deg(lo) h], ...
             'std',sd,'q',q,'ns',satno(:));

if nargin < 8 || isempty(options), options = struct('ProMod',1); end
static = isfield(options,'ProMod') && options.ProMod == 0;
if static
    i = find(fix,1,'last'); if isempty(i), i = rn; end
    sol.static = xyz(i,:);
end
if isempty(filename), return, end

fid = fopen(filename,'w');
if fid < 0, error('write_solution: cannot write %s', filename); end
fprintf(fid,'%% PPPH-UAV solution\n');
fprintf(fid,'%% marker name      : %s\n', data.rnx.head.marker.name);
if static
    fprintf(fid,'%% mode             : static\n');
    fprintf(fid,'%% static XYZ (m)   : %.4f %.4f %.4f\n', sol.static);
else
    fprintf(fid,'%% mode             : kinematic\n');
end
fprintf(fid,'%% epochs           : %d, fixed %d (%.1f %%)\n', rn, sum(fix), 100*mean(fix));
fprintf(fid,'%% %4s %12s %14s %14s %14s %14s %14s %10s %7s %7s %7s %2s %3s\n', ...
    'week','sow(s)','X(m)','Y(m)','Z(m)','lat(deg)','lon(deg)','h(m)','sN(m)','sE(m)','sU(m)','Q','ns');
for i = 1:rn
    if any(isnan(xyz(i,:))), continue, end
    fprintf(fid,'%6d %12.3f %14.4f %14.4f %14.4f %14.9f %14.9f %10.4f %7.4f %7.4f %7.4f %2d %3d\n', ...
        week(i), sow(i), xyz(i,:), sol.llh(i,:), sd(i,:), q(i), satno(i));
end
fclose(fid);
end
