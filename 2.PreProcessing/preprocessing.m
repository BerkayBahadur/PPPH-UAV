function [data] = preprocessing(data,options)
% PREPROCESSING  Signal selection, satellite positions, elevations and
% cycle-slip / outlier handling.
%
% Options used (see default_options for all of them):
% options.system    : constellations to use (s_obs)
% options.ApproxPos : a-priori receiver position (c_apos)
% options.elvang    : elevation mask (deg)
% options.CSMethod  : 2 (default) cycle slips with persistence check and
%                       Doppler aid (d_cycslp2); single-epoch outliers are
%                       left to the robust Kalman filter
%                     1 original (d_outliers + d_cycslp: every single-epoch
%                       GF/MW jump breaks the arc)
% options.CSRepair  : (CSMethod 2) 2 (default) repair half-cycle and integer
%                       slips whose size Doppler, GF and MW determine
%                       unambiguously, 1 half-cycle slips only, 0 none
% options.ArcMWCheck: 1 (default) remove arcs whose MW deviates from its
%                       moving median (ArcMWWin s) by > ArcMWThr cycle in
%                       more than ArcMWRatio of the epochs (d_outliers_ar);
%                       2 deviation from the arc mean; 0 off
% options.HalfCycFix: 1 shift arcs with an unflagged constant half-cycle
%                       phase offset by 0.5 cycle (d_halfcyc, default), 0 off
% options.BDSCodeMP : 1 (default) correct the BDS-2 IGSO/MEO satellite-
%                       induced code bias (c_bdsmp), 0 off
if nargin<2, options = struct; end
csm = 2;
if isfield(options,'CSMethod') && ~isempty(options.CSMethod), csm = options.CSMethod; end
arm = 1;
if isfield(options,'ArcMWCheck') && ~isempty(options.ArcMWCheck), arm = options.ArcMWCheck; end
elv = 10;
if isfield(options,'elvang') && ~isempty(options.elvang), elv = options.elvang; end

[data] = s_obs(data,options);

[data] = c_apos(data,options);      % a-priori position and satellite positions

[data] = c_local(data,elv);

[data] = c_bdsmp(data,options);     % BDS-2 satellite-induced code bias

[data] = d_clkjmp(data);

if csm == 1
    [data] = d_outliers(data);
    [data] = d_cycslp(data);
else
    [data] = d_cycslp2(data,options);
end

[data] = d_halfcyc(data,options);   % unflagged half-cycle offsets of whole arcs

[data] = c_arcobs(data);

if arm
    [data] = d_outliers_ar(data,options);
end

end
