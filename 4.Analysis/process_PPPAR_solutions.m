function pppar_sol = process_PPPAR_solutions(input_filename, data, xs, offsetBody, output_filename, sd, accScale)
% PROCESS_PPPAR_SOLUTIONS  UAV module: camera (image) positions from the
% PPP-AR trajectory.
%
%   pppar_sol = process_PPPAR_solutions(input_filename, data, xs, offsetBody, output_filename)
%   pppar_sol = process_PPPAR_solutions(..., output_filename, sd, accScale)
%
% input_filename  CSV file of the camera events with the columns
%                 image_name, gps_timestamp (GPS seconds of week),
%                 gps_week, yaw, pitch, roll (deg)
% data            output of datahandling/preprocessing (epoch times)
% xs              trajectory, ECEF X Y Z (m) per epoch; an optional 4th
%                 column is the receiver clock offset (s), e.g. fxpos of
%                 modelandfiltering. Epochs with NaN are skipped.
% offsetBody      lever arm from the GNSS antenna phase centre to the
%                 camera projection centre in the body frame [forward
%                 right down] (m)
% output_filename (optional) output text file, one line per image:
%                 image_name, lon, lat, h (ellipsoidal), 0, 0, 0
%                 and, when sd is given, accuracy horizontal and vertical
%                 (m, rounded to cm, at least 0.01), e.g. for the Pix4D /
%                 Metashape camera accuracy
% sd              (optional) std north/east/up (m) of every epoch, e.g.
%                 sol.std of write_solution (formal filter std)
% accScale        (optional) [horizontal vertical] factors applied to the
%                 formal std (default [1.3 2.7], options.UAVAccScale). The
%                 filter std is too optimistic for high-rate kinematic data
%                 (time-correlated errors); the defaults are the ratios of
%                 the real errors (vs an RTKLIB PPK, FLY_0098 example) to the
%                 formal std. Horizontal = sqrt((sN^2+sE^2)/2).
%
% The antenna positions are interpolated (cubic spline) to the event times,
% the std linearly. Events outside the time span of the trajectory are not
% extrapolated: their positions are NaN and they are not written to the
% output file.

data_table = readtable(input_filename);
need = {'image_name','gps_timestamp','gps_week','yaw','pitch','roll'};
miss = need(~ismember(need, data_table.Properties.VariableNames));
if ~isempty(miss)
    error('process_PPPAR_solutions: column(s) missing in %s: %s', input_filename, strjoin(miss,', '));
end
if nargin < 4 || isempty(offsetBody), offsetBody = [0 0 0]; end
offsetBody = offsetBody(:)';

ypr_data.image_number = cellstr(string(data_table.image_name));
ypr_data.yaw   = data_table.yaw;
ypr_data.pitch = data_table.pitch;
ypr_data.roll  = data_table.roll;

% GPS time of the epochs (absolute seconds since the GPS epoch)
y0 = data.rnx.head.time.first(1);
d0 = days(datetime(y0,1,1) - datetime(1980,1,6)) + data.rnx.head.time.doy - 1;
tg = d0*86400 + data.rnx.obs.ep(:,1);
tg(tg < tg(1) - 43200) = tg(tg < tg(1) - 43200) + 86400;      % day boundary
% Receiver time tags -> GPS time. The RINEX epochs are receiver time tags
% (t_tag = t_GPS + dtr); the estimated positions belong to t_GPS. For a
% receiver that does not steer its clock (dtr of up to a few ms) the error
% at UAV speed is decimetres along the track.
if size(xs,2) >= 4
    dtr = xs(:,4); dtr(isnan(dtr)) = 0;
    tg = tg - dtr;
end

useAcc = nargin >= 6 && ~isempty(sd);
if nargin < 7 || isempty(accScale), accScale = [1.3 2.7]; end
if useAcc && size(sd,1) ~= size(xs,1)
    error('process_PPPAR_solutions: sd must have one row per epoch (%d), not %d.', size(xs,1), size(sd,1));
end
ok = all(isfinite(xs(:,1:3)),2) & isfinite(tg);
tg0 = tg;
[tg, iu] = unique(tg(ok));
X = xs(ok,1:3); X = X(iu,:);
if numel(tg) < 4, error('process_PPPAR_solutions: too few valid trajectory epochs.'); end

[c_lat,c_lon,hh] = xyz2ell(X(:,1),X(:,2),X(:,3));
lat = rad2deg(c_lat); lon = rad2deg(c_lon);

te = data_table.gps_week*604800 + data_table.gps_timestamp;   % event times
in = te >= tg(1) & te <= tg(end);
if any(~in)
    warning('PPPH:events','%d of %d camera events are outside the GNSS trajectory and are skipped.', sum(~in), numel(in));
end

pppar_sol.gps_timestamp = data_table.gps_timestamp;
pppar_sol.gps_week      = data_table.gps_week;
pppar_sol.lat_uncorrected = NaN(numel(te),1);
pppar_sol.lon_uncorrected = NaN(numel(te),1);
pppar_sol.h_uncorrected   = NaN(numel(te),1);
pppar_sol.lat_uncorrected(in) = interp1(tg, lat, te(in), 'spline');
pppar_sol.lon_uncorrected(in) = interp1(tg, lon, te(in), 'spline');
pppar_sol.h_uncorrected(in)   = interp1(tg, hh,  te(in), 'spline');

% lever arm: body frame -> NED -> NEU -> ECEF
offsetXYZ = NaN(numel(te),3);
for i = find(in)'
    oNED = body2NED(ypr_data.yaw(i), ypr_data.pitch(i), ypr_data.roll(i), offsetBody);
    oNEU = [oNED(1:2) -oNED(3)];
    offsetXYZ(i,:) = NEU2xyz(oNEU, deg2rad(pppar_sol.lat_uncorrected(i)), deg2rad(pppar_sol.lon_uncorrected(i)));
end

[pppar_sol.x_uncorrected, pppar_sol.y_uncorrected, pppar_sol.z_uncorrected] = ...
    plh2xyz(pppar_sol.lat_uncorrected, pppar_sol.lon_uncorrected, pppar_sol.h_uncorrected);

pppar_sol.x_corrected = pppar_sol.x_uncorrected + offsetXYZ(:,1);
pppar_sol.y_corrected = pppar_sol.y_uncorrected + offsetXYZ(:,2);
pppar_sol.z_corrected = pppar_sol.z_uncorrected + offsetXYZ(:,3);

[lat_c,lon_c,pppar_sol.h_corrected] = xyz2ell(pppar_sol.x_corrected,pppar_sol.y_corrected,pppar_sol.z_corrected);
pppar_sol.lat_corrected = rad2deg(lat_c);
pppar_sol.lon_corrected = rad2deg(lon_c);
pppar_sol.image_name = ypr_data.image_number;
pppar_sol.valid = in;

% camera position accuracy (scaled formal std, linear interpolation)
pppar_sol.acc_h = NaN(numel(te),1);
pppar_sol.acc_v = NaN(numel(te),1);
if useAcc
    sh = sqrt((sd(:,1).^2 + sd(:,2).^2)/2); sv = sd(:,3);
    g = ok & isfinite(sh) & isfinite(sv);
    [tu, ig] = unique(tg0(g));
    sh = sh(g); sv = sv(g);
    if numel(tu) >= 2
        pppar_sol.acc_h(in) = accScale(1)*interp1(tu, sh(ig), te(in), 'linear', 'extrap');
        pppar_sol.acc_v(in) = accScale(2)*interp1(tu, sv(ig), te(in), 'linear', 'extrap');
    end
end

if nargin >= 5 && ~isempty(output_filename)
    fileID = fopen(output_filename, 'w');
    if fileID < 0, error('process_PPPAR_solutions: cannot write %s', output_filename); end
    for i = find(in)'
        fprintf(fileID, '%s,%.8f,%.8f,%.3f,%.1f,%.1f,%.1f', ...
            ypr_data.image_number{i}, ...
            pppar_sol.lon_corrected(i), ...
            pppar_sol.lat_corrected(i), ...
            pppar_sol.h_corrected(i), ...
            0, 0, 0);
        if useAcc   % rounded to cm, at least 1 cm
            fprintf(fileID, ',%.2f,%.2f', max(round(pppar_sol.acc_h(i),2),0.01), ...
                max(round(pppar_sol.acc_v(i),2),0.01));
        end
        fprintf(fileID, '\n');
    end
    fclose(fileID);
end
end
