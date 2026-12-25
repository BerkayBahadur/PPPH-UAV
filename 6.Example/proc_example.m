% PPPH-UAV example: the complete processing of a UAV flight, from the raw
% GNSS observations to the camera input file of the photogrammetric software.
%
%   1. kinematic PPP-AR trajectory of the UAV antenna     -> FLY_0098.pos
%   2. camera positions (event times, lever arm), IGS14   -> output.txt
%   3. IGS14 -> TUREF (frame of the ground control points)
%   4. Pix4D camera input file                            -> FLY_0098_pix4d_input.csv
%   5. comparison with the RTKLIB PPK of the same flight (N/E/U)
%
% Just run this file; the folders are set by the script itself.
%
% Only the files and the options that differ from the defaults need to be
% set; every other option is taken from default_options (type
% "help default_options" for the full list). The options below are the
% most important ones, written out with their default values as a
% starting point.
%
% Example data (u-blox F9P on a fixed-wing UAV, 5 Hz) and products: see
% README.md in this folder.

clearvars
exdir = fileparts(mfilename('fullpath'));      % this folder (6.Example)
addpath(genpath(fileparts(exdir)));            % PPPH-UAV and its subfolders
inEx  = @(name) fullfile(exdir, name);

% ------------------------------------------------------------------ files
files.rnx  = inEx('FLY_0098.obs');
% Products: WUM (Wuhan) rapid MGEX. Its bias file has the Galileo E5b
% (C7X/L7X) and BDS C2I/C7I biases that the receiver signals need, so that
% Galileo and BeiDou take part in ambiguity resolution.
files.sp3  = inEx('WUM0MGXRAP_20223090000_01D_05M_ORB.SP3');
files.clk  = inEx('WUM0MGXRAP_20223090000_01D_30S_CLK.CLK');
files.osb  = inEx('WUM0MGXRAP_20223090000_01D_01D_OSB.BIA');
% ANTEX file of the products' frame (IGS14 for 2022 products, igs20.atx for
% IGS20 products). The example igs14.atx is the IGS file with the receiver
% antenna of the RINEX header (TALHC882E NONE, nominal PCO) appended.
files.atx  = inEx('igs14.atx');
% files.uatx = 'user_antennas.atx'; % antennas missing from the IGS file, in a separate ANTEX file
% files.blq = 'station.blq';        % ocean tide loading (options.OceanLoad = 1)

% ---------------------------------------------------------------- general
options.ProMod    = 1;      % 1 kinematic, 0 static
options.system    = struct('gps',1,'glo',1,'gal',1,'bds',1);   % constellations
options.elvang    = 10;     % elevation mask (deg)
options.clkint    = 30;     % clock file interval (s)
options.AntType   = '';     % receiver antenna: '' = RINEX header (here TALHC882E NONE), or e.g. 'TALHC882E NONE'
options.ApproxPos = 'auto'; % a-priori position: 'auto' code solution, 'header' RINEX header

% ----------------------------------------------------------------- models
options.SatClk = 1; options.SatAPC = 1; options.RecAPC = 1; options.RecARP = 1;
options.RelClk = 1; options.SatWind = 1; options.AtmTrop = 1; options.RelPath = 1;
options.Solid  = 1;
options.OceanLoad = 0;      % 1 ocean tide loading (needs files.blq)

% ------------------------------------------------------------------ filter
options.KinModel  = 1;      % kinematic position: 1 white noise, 0 random walk
options.StateRate = 5;      % s, two-rate filter for high-rate kinematic data (0 off)
options.Smooth    = 1;      % forward-backward smoothing
options.NosTrop   = 1; options.NosTrop2 = -8;   % ZWD random walk 1e-8 m^2/s
options.CodeStd   = 3;      % zenith code std (m)
options.PhaseStd  = 0.003;  % zenith phase std (m)
options.Robust    = 1;      % robust Kalman filter (IGG III)

% ---------------------------------------------------- ambiguity resolution
options.AR         = 1;     % 1 PPP-AR, 0 float only
options.ARMinSat   = 6;     % minimum number of NL ambiguities
options.ARRatio    = 3;     % ratio test threshold
options.ARHold     = 1;     % hold validated integers
options.ARFeedback = 1;     % fix-and-hold

% --------------------------------------------------------------- UAV module
events    = inEx('input_example.csv');   % camera events (image_name, gps_timestamp, gps_week, yaw, pitch, roll)
leverArm  = [0.3054 0.022 0.0478]; % antenna -> camera [forward right down] (m) of this UAV; [0 0 0] = antenna positions

% ------------------------------------------- frame of the control points
toTUREF   = true;                            % false: camera file stays in the product frame (IGS14)
velocity  = [-0.01333 -0.00114 0.01244];     % ITRF velocity of the site, X Y Z (m/year)
flightDay = [2022 11 5];                     % year month day

% ---------------------------------------------------------------- outputs
posFile   = inEx('FLY_0098.pos');
camFile   = inEx('output.txt');
pix4dFile = inEx('FLY_0098_pix4d_input.csv');
ppkFile   = inEx('FLY_0098_RX1RII_PayloadTagging_RTKLIB_final.csv');   % reference (TUREF)

% ------------------------------------------------------------ input check
need = [struct2cell(files); {events}];
miss = need(~cellfun(@isfile, need));
if ~isempty(miss)
    error('proc_example:files', ['Missing input file(s):\n  %s\nDownload the example ' ...
        'dataset (https://doi.org/10.5281/zenodo.18981904) and extract it into\n  %s'], ...
        strjoin(miss, '\n  '), exdir);
end

% --------------------------------------------- 1. PPP-AR trajectory (IGS14)
[data,options] = datahandling(files,options);

[data] = preprocessing(data,options);

[xs,pks,kofs,ress,satno,fxpos,tfxl] = modelandfiltering(data,options);

sol = write_solution(posFile, data, xs, pks, fxpos, tfxl, satno, options);
fprintf('Trajectory: %d epochs, %.1f %% fixed -> %s\n', numel(sol.q), 100*mean(sol.q==1), posFile);

% ---------------------------------------------- 2. camera positions (IGS14)
% with sol.std the accuracy columns (horizontal, vertical, m) are written
% too: formal std scaled by options.UAVAccScale
pppar_sol = process_PPPAR_solutions(events, data, fxpos, leverArm, camFile, ...
    sol.std, options.UAVAccScale);
ok = pppar_sol.valid;
fprintf('Camera positions: %d of %d images -> %s\n', sum(ok), numel(ok), camFile);

% --------------------------------------------------------- 3. IGS14 -> TUREF
cam = [pppar_sol.x_corrected pppar_sol.y_corrected pppar_sol.z_corrected];
if toTUREF
    cam = itrf2turef(cam, velocity, flightDay);
end
lat = NaN(size(ok)); lon = lat; alt = lat;
[la,lo,alt(ok)] = xyz2ell(cam(ok,1), cam(ok,2), cam(ok,3));
lat(ok) = rad2deg(la); lon(ok) = rad2deg(lo);

% ---------------------------------------------------- 4. Pix4D camera input
ev   = readtable(events);
ypr  = [ev.yaw ev.pitch ev.roll];
opk  = ypr2opk(ypr);
acc  = max(round([pppar_sol.acc_h pppar_sol.acc_v],2), 0.01);   % cm, at least 1 cm
name = string(pppar_sol.image_name);
fid  = fopen(pix4dFile, 'w');
if fid < 0, error('proc_example:write', 'Cannot write %s', pix4dFile); end
fprintf(fid, 'image,lon,lat,alt,yaw,pitch,roll,omega,phi,kappa,accuracy horizontal [m], accuracy vertical [m]\n');
for i = find(ok)'
    fprintf(fid, '%s,%.9f,%.9f,%.3f,%.1f,%.1f,%.1f,%.2f,%.2f,%.2f,%.2f,%.2f\n', ...
        name(i), lon(i), lat(i), alt(i), ypr(i,:), opk(i,:), acc(i,:));
end
fclose(fid);
fprintf('Pix4D camera input -> %s\n', pix4dFile);

% ------------------------------------- 5. comparison with the RTKLIB PPK
if toTUREF && isfile(ppkFile)
    P = readtable(ppkFile, 'VariableNamingRule', 'preserve');
    [~,ia,ib] = intersect(name, string(P.image), 'stable');
    k = ok(ia); ia = ia(k); ib = ib(k);
    [X,Y,Z] = plh2xyz(P.lat(ib), P.lon(ib), P.alt(ib));
    d  = cam(ia,:) - [X Y Z];
    sb = sind(P.lat(ib)); cb = cosd(P.lat(ib)); sl = sind(P.lon(ib)); cl = cosd(P.lon(ib));
    neu = 100*[-sb.*cl.*d(:,1) - sb.*sl.*d(:,2) + cb.*d(:,3), ...
               -sl.*d(:,1) + cl.*d(:,2), ...
                cb.*cl.*d(:,1) + cb.*sl.*d(:,2) + sb.*d(:,3)];
    fprintf('\nPPPH-UAV - RTKLIB PPK at %d images (cm)   North    East      Up\n', size(neu,1));
    fprintf('  mean                                  %7.2f %7.2f %7.2f\n', mean(neu,1));
    fprintf('  std                                   %7.2f %7.2f %7.2f\n', std(neu,0,1));
    fprintf('  RMS                                   %7.2f %7.2f %7.2f\n', sqrt(mean(neu.^2,1)));
end

% ======================================================== local functions
function xyz = itrf2turef(xyz, vel, ymd)
% ITRF at the measurement epoch -> TUREF (ITRF96, epoch 2005.0).
% xyz: n x 3 (m), vel: ITRF velocity X Y Z (m/year), ymd: [year month day].
% Uses the ITRF2020 -> ITRF96 parameters (reference epoch 2015.0). They are
% applied to the IGS14 (ITRF2014) coordinates of this example as in our
% own processing of this flight; ITRF2014 and ITRF2020 differ by a few mm.
t  = ymd(1) + (ymd(2)-1)/12 + (ymd(3)-1)/365.25;
dt = t - 2015.0;
T  = ([6.5 -3.9 -77.9] + dt*[0.1 -0.6 -3.1]) / 1000;        % m
D  = (3.98 + dt*0.12) * 1e-9;                               % scale
rz = deg2rad((0.36 + dt*0.02) / 3600000);                   % mas -> rad
xyz = xyz + T + D*xyz + rz*[-xyz(:,2) xyz(:,1) zeros(size(xyz,1),1)] ...
    + (2005.0 - t)*vel;
end

function opk = ypr2opk(ypr)
% Yaw, pitch, roll (body -> NED) -> omega, phi, kappa (image -> ENU), deg;
% camera looking down, top of the image in the flight direction.
S = [0 1 0; 1 0 0; 0 0 -1];                                 % NED <-> ENU axes
opk = zeros(size(ypr));
for i = 1:size(ypr,1)
    y = ypr(i,1); p = ypr(i,2); r = ypr(i,3);
    C = [cosd(y) -sind(y) 0; sind(y) cosd(y) 0; 0 0 1] * ...
        [cosd(p) 0 sind(p); 0 1 0; -sind(p) 0 cosd(p)] * ...
        [1 0 0; 0 cosd(r) -sind(r); 0 sind(r) cosd(r)];
    R = S*C*S;
    opk(i,:) = [atan2d(-R(2,3),R(3,3)) asind(R(1,3)) atan2d(-R(1,2),R(1,1))];
end
end
