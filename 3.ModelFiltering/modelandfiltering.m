function [xs,pks,kofs,ress,satno,fxpos,tfxl] = modelandfiltering(data,options,waitbarHandle,progressStart,progressEnd)
% Modelling and Kalman filtering.
%
% options.Smooth   : 1 (default) forward-backward smoothing: the filter is
%                    run forward and backward in time and the two position
%                    solutions are combined with their variances. This removes
%                    most of the convergence error at the start of the data.
%                    0 = forward filter only.
% options.ARSmooth : 1 ambiguity resolution on the smoothed float solution
%                    (with Smooth = 1): at every epoch the forward filtered
%                    state and the backward predicted state are combined
%                    (two-filter smoother, full covariance) and the NL
%                    ambiguities are resolved on that combination; the
%                    fixed positions and NL fixes then come from it.
%                    0 (default) the fixed positions of the two runs are
%                    combined.
% options.KinModel : kinematic position model (options.ProMod == 1)
%                    1 (default) white noise: the position is re-estimated
%                      freely at every epoch with the a-priori std
%                      options.KinPosStd (default 100 m); suited to any
%                      platform without a dynamic model (UAV, vehicle)
%                    0 random walk with options.NosPos
% options.ProMod   : 0 static: one position for the whole session
% options.AR       : 1 (default) ambiguity resolution (f_ambiguity3),
%                    0 float solution only (fxpos = float position)
% All options and their defaults: see default_options.
%
% Outputs refer to the forward run except xs(:,1:3), pks(:,1:3) and
% fxpos(:,1:3), which are smoothed. fxpos(:,4) is the receiver clock (s).

% Check if waitbar parameters are provided
useWaitbar = false;
if nargin >= 3 && ~isempty(waitbarHandle)
    useWaitbar = true;
    if nargin < 4
        progressStart = 0.5; % Default start progress
    end
    if nargin < 5
        progressEnd = 0.9; % Default end progress
    end
else
    waitbarHandle = []; progressStart = 0; progressEnd = 1;
end

doSmooth = ~isfield(options,'Smooth') || isempty(options.Smooth) || options.Smooth == 1;
if ~doSmooth || size(data.rnx.pob,1) < 2
    [xs,pks,kofs,ress,satno,fxpos,tfxl] = run_filter(data,options,useWaitbar,waitbarHandle,progressStart,progressEnd);
    return
end

arSm = isfield(options,'ARSmooth') && ~isempty(options.ARSmooth) && options.ARSmooth == 1;

% ---- forward run
pmid = progressStart + (progressEnd - progressStart)/2;
if arSm
    [xs,pks,kofs,ress,satno,fxpos,tfxl,fst] = run_filter(data,options,useWaitbar,waitbarHandle,progressStart,pmid);
else
    [xs,pks,kofs,ress,satno,fxpos,tfxl] = run_filter(data,options,useWaitbar,waitbarHandle,progressStart,pmid);
    fst = [];
end

% ---- backward run: the same filter on the time-reversed data, starting at
% the last forward position
datb = reverse_epochs(data);
datb.rnx.head.rec.pos = xs(end,1:3);
if arSm
    fst.s = cellfun(@(s) s(:), fst.s, 'UniformOutput', false);
    [xb,pb,~,~,~,fb,~,~,cmb] = run_filter(datb,options,useWaitbar,waitbarHandle,pmid,progressEnd,fst);
    clear fst
else
    [xb,pb,~,~,~,fb] = run_filter(datb,options,useWaitbar,waitbarHandle,pmid,progressEnd);
end
xb = flip(xb,1); pb = flip(pb,1); fb = flip(fb,1);

% ---- combination (inverse-variance weighting per coordinate)
% (fxpos is weighted with the float variances of the two runs)
pf = pks(:,1:3);
[xs(:,1:3), pks(:,1:3)] = combine(xs(:,1:3), pf, xb(:,1:3), pb(:,1:3));
fxpos(:,1:3) = combine(fxpos(:,1:3), pf, fb(:,1:3), pb(:,1:3));

% ---- ambiguity resolution on the smoothed float solution (options.ARSmooth = 1):
% where it succeeds, it replaces the fixed position and the NL fixes
if arSm
    cfx = flip(cmb.fx,1); cfl = flip(cmb.fl,1);
    ok = ~any(isnan(cfx),2);
    fxpos(ok,1:3) = cfx(ok,:);
    tfxl(:,:,2) = cfl;
end
end

function [data] = reverse_epochs(data)
% flip every epoch-indexed array of the observation and satellite data
data.rnx.obs.ep = flip(data.rnx.obs.ep,1);
data.rnx.pob    = flip(data.rnx.pob,1);
data.rnx.sob    = flip(data.rnx.sob,1);
data.sat.tfs    = flip(data.sat.tfs,1);
data.sat.crt    = flip(data.sat.crt,1);
data.sat.lcl    = flip(data.sat.lcl,1);
end

function [x,p] = combine(x1,p1,x2,p2)
% inverse-variance combination; falls back to the available solution
w1 = 1./p1; w2 = 1./p2;
w1(~isfinite(w1) | isnan(x1)) = 0;
w2(~isfinite(w2) | isnan(x2)) = 0;
x1(isnan(x1)) = 0; x2(isnan(x2)) = 0;
p = 1./(w1 + w2);
x = (w1.*x1 + w2.*x2).*p;
x(w1+w2==0) = NaN;
end

function [xs,pks,kofs,ress,satno,fxpos,tfxl,fst,cmb] = run_filter(data,options,useWaitbar,waitbarHandle,progressStart,progressEnd,fwd)
% fst : filtered states of every epoch (stored when requested, for the
%       ambiguity resolution on the smoothed float solution)
% fwd : fst of the forward run, given to the backward run; at every epoch
%       the forward filtered state is combined with the backward predicted
%       state (two-filter smoother) and the ambiguities are resolved on the
%       combined float solution -> cmb.fx (fixed position or NaN), cmb.fl
if nargin < 7, fwd = []; end
keepSt = nargout >= 8 && isempty(fwd);
fst = []; cmb = [];

rn = size(data.rnx.pob,1);
cn = size(data.rnx.pob,2);

% Update waitbar with initial message if available
if useWaitbar
    waitbar(progressStart, waitbarHandle, {'Please wait...' 'Initializing modeling process...'});
end

cv = 299792458;
freq = data.freq; wavl = data.wavl;

mopt = zeros(1,11);
mopt( 1) = options.SatClk;
mopt( 2) = options.SatAPC;
mopt( 3) = options.RecAPC;
mopt( 4) = options.RecARP;
mopt( 5) = options.RelClk;
mopt( 6) = options.SatWind;
mopt( 7) = options.AtmTrop;
mopt( 9) = options.RelPath;
mopt(11) = options.Solid;
% Ocean tide loading (options.OceanLoad = 1, needs files.blq with the station)
useOtl = isfield(options,'OceanLoad') && ~isempty(options.OceanLoad) && options.OceanLoad == 1 && ...
         isfield(data,'otl') && ~isempty(data.otl);
mopt(10) = useOtl;

% TT - (RINEX time system), seconds
switch upper(strtrim(data.rnx.head.time.system))
    case {'','GPS','GAL','QZS','IRN'}
        dt = 51.184;                 % TT - GPST = 32.184 + 19
    case 'BDT'
        dt = 65.184;                 % BDT = GPST - 14 s
    otherwise                        % GLO / UTC based time scales
        frst = data.rnx.head.time.first;
        [~,mjd] = cal2jul(frst(1), frst(2), frst(3), (frst(4)*3600 + frst(5)*60 + frst(6)));
        dt  = 32.184 + d_leap(mjd);  % TT - UTC
end

arp = data.rnx.head.ant.hen;
if size(arp,1)~=1
    arp = arp';
end

atx = data.atx;
rapc = data.atx.rcv;

[bp0,~,sit] = d_system(data);      % X Y Z ZWD + receiver clocks

% Tropospheric horizontal gradients (options.TroGrad = 1): two random-walk
% states Gn, Ge appended after the receiver clocks (options.idxGrad).
useGrad = isfield(options,'TroGrad') && ~isempty(options.TroGrad) && options.TroGrad == 1;
grdInit = 0.003;     % a-priori sigma of the gradients (m)
grdNois = 1e-11;     % process noise (m^2/s), about 0.2 mm/sqrt(h)
if isfield(options,'IntGrad') && ~isempty(options.IntGrad), grdInit = options.IntGrad; end
if isfield(options,'NosGrad') && ~isempty(options.NosGrad), grdNois = options.NosGrad; end

% Receiver antenna PCV (options.RecPCV = 1): constant elevation-dependent
% phase centre variation of the iono-free combination, estimated as a
% polynomial in the normalised zenith angle x = z/90deg:
%   PCV(z) = p1*x + p2*x^2 + p3*x^3 + p4*x^4
% A constant PCO is not separable from a white-noise position, so only the
% shape is estimated. Use it when the antenna has no calibration.
usePCV  = isfield(options,'RecPCV') && ~isempty(options.RecPCV) && options.RecPCV == 1;
nPCV    = 4*usePCV;
pcvInit = 0.01;      % a-priori sigma of each coefficient (m)
if isfield(options,'IntPCV') && ~isempty(options.IntPCV), pcvInit = options.IntPCV; end

% GLONASS inter-frequency code bias of the receiver (options.GloIFB = 1):
% one constant state b, the code of a GLONASS satellite on frequency channel
% k is biased by b*k (m). Its mean over the channels goes into the GLONASS
% receiver clock; the phase is not affected (absorbed by the float
% ambiguities). Use it when the receiver has no GLONASS code biases.
useIFB  = isfield(options,'GloIFB') && ~isempty(options.GloIFB) && options.GloIFB == 1 && ...
          any(any(data.rnx.pob(:,33:58)==1));
ifbInit = 1.0;       % a-priori sigma (m per channel)
if isfield(options,'IntGloIFB') && ~isempty(options.IntGloIFB), ifbInit = options.IntGloIFB; end

bp = bp0 + 2*useGrad + nPCV + useIFB;
options.idxGrad = bp0 + (1:2*useGrad);              % read by f_rkalman
options.idxPCV  = bp0 + 2*useGrad + (1:nPCV);
options.idxIFB  = bp0 + 2*useGrad + nPCV + (1:double(useIFB));

fs = bp + cn;
xs   = zeros(rn,fs);
pks  = NaN(rn,fs);      % variances of the states (diagonal of P) per epoch
kofs = zeros(bp,bp,rn);
ress = NaN(rn,cn,4);    % (:,:,1) code, (:,:,2) phase residuals; (:,:,3:4) the same
                        % before the robust re-weighting (standard Kalman update)
satno = NaN(rn,1);
pres = NaN(rn,cn,2);

refs = NaN(1,5);
stes = NaN(1,5);
sdwl = NaN(rn,cn);
tfxl = NaN(rn,cn,2);

fxll  = NaN(1,cn);
fxpos = NaN(rn,3);
% ambiguity-resolution state between epochs (see f_ambiguity3): previous NL
% fixes, candidate integers and their count, held NL and WL integers
ars = struct('pfxll',NaN(1,cn),'cand',NaN(1,cn),'cnt',zeros(1,cn),'hold',NaN(1,cn),'hwl',NaN(1,cn),'D',[],'nif',[]);
% ambiguity resolution (options.AR = 1, default; 0 float solution only)
doAR = ~(isfield(options,'AR') && ~isempty(options.AR) && options.AR == 0);
% fix-and-hold: the validated SD ambiguities constrain the filter state
% (options.ARFeedback = 1, default, only with ARHold = 1; 0 off). It keeps
% the fixed solution continuous after the first fix and lets the float
% states profit from the fixed ambiguities.
arFb = doAR && ~(isfield(options,'ARFeedback') && ~isempty(options.ARFeedback) && options.ARFeedback == 0) && ...
       ~(isfield(options,'ARHold') && ~isempty(options.ARHold) && options.ARHold == 0);
arFbStd = 0.001;    % std of the SD ionosphere-free ambiguity constraint (m)
if isfield(options,'ARFeedbackStd') && ~isempty(options.ARFeedbackStd), arFbStd = options.ARFeedbackStd; end
if keepSt
    fst.x = cell(rn,1); fst.p = cell(rn,1); fst.s = cell(rn,1);
end
if ~isempty(fwd)
    cmb.fx = NaN(rn,3); cmb.fl = NaN(rn,cn);
    arsC = ars;            % AR state of the combined solution
end

% Calculate progress increment per iteration if waitbar is being used
if useWaitbar
    progressRange = progressEnd - progressStart;
    progressStep = progressRange / rn;
end

grid = load('gpt3_5.mat');   % GPT3 grid, loaded once

whiteNoise = options.ProMod == 1 && (~isfield(options,'KinModel') || isempty(options.KinModel) || options.KinModel == 1);
wnVar = 100^2;               % a-priori position variance of every epoch (m^2)
if isfield(options,'KinPosStd') && ~isempty(options.KinPosStd), wnVar = options.KinPosStd^2; end
vb = ~isfield(options,'Verbose') || isempty(options.Verbose) || options.Verbose > 0;

% options.StateRate (s, default 5; 0 = off): two-rate filter. The
% slowly varying states (ambiguities, troposphere, gradients, IFB) are carried
% only from "state epochs" spaced StateRate seconds apart. Every other epoch
% gets its position (and clocks) from its own observations with the carried
% states as prior, but its update is not carried forward, so time-correlated
% errors of high-rate data (multipath, receiver code smoothing) do not
% accumulate in the slow states. An epoch at which a satellite starts a new
% arc (new satellite or a break since the last state epoch) is promoted to a
% state epoch, so arc restarts are handled immediately. Kinematic white-noise
% position only (without it the default is off). With data at intervals
% >= StateRate every epoch is a state epoch, i.e. the ordinary filter.
stRate = 5;
stSet = isfield(options,'StateRate') && ~isempty(options.StateRate);
if stSet, stRate = options.StateRate; end
if stRate > 0 && ~whiteNoise
    stRate = 0;              % kinematic white-noise model only (see check_options)
end
xC = []; pC = []; iC = 0; brk = false(1,cn); nSt = 0; isSt = true;

for i=1:rn
    % Update waitbar with current epoch progress
    if useWaitbar
        currentProgress = progressStart + ((i-1) * progressStep);
        waitbar(currentProgress, waitbarHandle, {'Modeling and filtering...' sprintf('Modeling epoch %d of %d (%.2f%%)', i, rn, currentProgress*100)});
    end
    
    year = data.rnx.head.time.first(1); mon = data.rnx.head.time.first(2); day = data.rnx.head.time.first(3);
    doy = data.rnx.head.time.doy; 
    secod = data.rnx.obs.ep(i,1);
    [~,mjd_tt] = cal2jul(year,mon,day,(secod+dt));        
    [~,mjd]    = cal2jul(year,mon,day,(secod));

    sun_xyz = c_sunpos(mjd_tt); 
    mon_xyz = c_moonpos(mjd_tt);

    r_xyz = data.rnx.head.rec.pos;
    if size(r_xyz,1)~=1
        r_xyz = r_xyz';
    end
    if useOtl
        otl_xyz = c_oload(data.otl, mjd, r_xyz)';   % ocean tide loading (ECEF, m)
    end

    [ellp] = xyz2plh(r_xyz,0);
    dlat = ellp(1);
    dlon = ellp(2);
    hell = ellp(3);

    [p,~,~,Tm,e,ah,aw,la] = t_gpt3(mjd,dlat,dlon,hell,grid.gpt3_grid);

    sats = find(data.rnx.pob(i,:) == 1);
    mn = size(sats,2)*4;
    model  = zeros(mn,32);

    t = 0;
    for k = sats
        if k<33
            sno = k;
            sapc = atx.gps;
            kc = 1;
        elseif k<59
            sno = k-32;
            sapc = atx.glo;
            kc = 2;
        elseif k<95
            sno = k-58;
            sapc = atx.gal;
            kc = 3;
        else
            sno = k-94;
            sapc = atx.bds;
            kc = 4;
        end
        bnd = data.rnx.band(k,:);   % RINEX bands of the selected pair

        for u=1:4
            t = t + 1;
            
            model(t,1) = year;
            model(t,2) = doy;
            model(t,3) = secod;
            model(t,4) = k;
            model(t,5) = data.sat.tfs(i,k);

            s_xyz = data.sat.crt(i,1:3,k);
            v_xyz = data.sat.crt(i,4:6,k);
            azi   = data.sat.lcl(i,k,1);
            elv   = data.sat.lcl(i,k,2);
            
            switch u
                case 1 
                    model(t,6 ) = data.rnx.sob(i,k,1);

                    sdt = c_satapc(s_xyz,r_xyz,sun_xyz,sapc,sno,bnd(1));
                    if ~isnan(sdt), model(t,16) = sdt; end

                    model(t,17) = c_recapc(s_xyz,r_xyz,rapc,kc,bnd(1),freq(k,1),azi,elv);

                case 2
                    model(t,6) = data.rnx.sob(i,k,3);
                    
                    sdt = c_satapc(s_xyz,r_xyz,sun_xyz,sapc,sno,bnd(2));
                    if ~isnan(sdt), model(t,16) = sdt; end

                    model(t,17) = c_recapc(s_xyz,r_xyz,rapc,kc,bnd(2),freq(k,2),azi,elv);
                case 3
                    model(t,6) = data.rnx.sob(i,k,2);
                    
                    sdt = c_satapc(s_xyz,r_xyz,sun_xyz,sapc,sno,bnd(1));
                    if ~isnan(sdt), model(t,16) = sdt; end
                    
                    model(t,17) = c_recapc(s_xyz,r_xyz,rapc,kc,bnd(1),freq(k,1),azi,elv);
                    
                    if i==1
                        prev=0;
                    else
                        if ~isnan(pres(i-1,k,1))
                            prev = pres(i-1,k,1);
                        else
                            prev = 0;
                        end
                    end
                    wu = c_windup(r_xyz,s_xyz,sun_xyz,prev);
                    pres(i,k,1) = wu;
                    model(t,20) = wu*wavl(k,1);
                    
                case 4
                    model(t,6) = data.rnx.sob(i,k,4);
                    sdt = c_satapc(s_xyz,r_xyz,sun_xyz,sapc,sno,bnd(2));
                    if ~isnan(sdt), model(t,16) = sdt; end
                    
                    model(t,17) = c_recapc(s_xyz,r_xyz,rapc,kc,bnd(2),freq(k,2),azi,elv);
                    
                    if i==1
                        prev=0;
                    else
                        if ~isnan(pres(i-1,k,2))
                            prev = pres(i-1,k,2);
                        else
                            prev = 0;
                        end
                    end
                    wu = c_windup(r_xyz,s_xyz,sun_xyz,prev);
                    pres(i,k,2) = wu;
                    model(t,20) = wu*wavl(k,2); 
            end
        
            model(t,8:10)  = s_xyz;
            
            model(t,11:13) = v_xyz;
            
            model(t,14) = norm(s_xyz - r_xyz);
            
            model(t,15) = -(data.sat.crt(i,7,k)*cv);
            
            model(t,18) = c_recarp(s_xyz,r_xyz,arp);
            
            model(t,19) = -(c_relclk(s_xyz,v_xyz));

            [Trop,Mwet,Mn,Me,ZHD,ZWD] = c_trop(r_xyz,s_xyz,mjd,p,ah,aw,Tm,e,la);
            
            model(t,21) = Trop;
            model(t,28) = Mwet;
            model(t,29) = Mn;
            model(t,30) = Me;
            model(t,31) = ZHD;
            model(t,32) = ZWD;
            
            model(t,23) = c_rpath(r_xyz,s_xyz);
            
            model(t,25) = c_solid(r_xyz,s_xyz,sun_xyz,mon_xyz);

            if useOtl   % projected like the solid tide: dot(d, (r-s)/|r-s|)
                lv = r_xyz - s_xyz;
                model(t,24) = dot(otl_xyz, lv/norm(lv));
            end
            
            model(t,26) = elv;
            
            model(t,27) = azi;
            
            full = model(t,15:25);
            model(t,7) = sum(full(mopt==1));
        end
    end
    
    % satellites whose observations or model are incomplete at this epoch
    % (e.g. an observation removed after preprocessing, no orbit or clock)
    % are left out of the filter for this epoch (their ambiguities restart
    % when they return, as after a data gap)
    if mn > 0
        bad = any(isnan(model(:,[6 7 8 9 10 26 28])),2);
        bad = any(reshape(bad,4,[]),1);
        if any(bad)
            keep = repelem(~bad,4);
            model = model(keep,:);
            sats  = sats(~bad);
        end
    end
    sls = sats;
    sno = size(sls,2);
    pno = bp + sno;
    meas = model;
    Q  = zeros(pno);

    % process noise is scaled by the actual time since the previous epoch
    % (data gaps, decimated data), not by the nominal RINEX interval
    tint = data.rnx.head.time.int;
    if i > 1
        jp = i - 1;
        if stRate > 0, jp = iC; end            % prediction from the last state epoch
        dtep = abs(data.rnx.obs.ep(i,1) - data.rnx.obs.ep(jp,1));
        if dtep > 43200, dtep = 86400 - dtep; end   % day boundary
        if isfinite(dtep) && dtep > 0, tint = dtep; end
    end

    if options.ProMod == 1
        Q(1,1) = (options.NosPos*10^(options.NosPos2))*(tint);
        Q(2,2) = (options.NosPos*10^(options.NosPos2))*(tint);
        Q(3,3) = (options.NosPos*10^(options.NosPos2))*(tint);
    end
    Q(4,4) = (options.NosTrop*10^(options.NosTrop2))*(tint);
    Q(5,5) = (options.NosClk*10^(options.NosClk2))*(tint);

    if bp0==6
        Q(6,6) = (options.NosClk*10^(options.NosClk2))*(tint);
    elseif bp0==7
        Q(6,6) = (options.NosClk*10^(options.NosClk2))*(tint);
        Q(7,7) = (options.NosClk*10^(options.NosClk2))*(tint);
    elseif bp0==8
        Q(6,6) = (options.NosClk*10^(options.NosClk2))*(tint);
        Q(7,7) = (options.NosClk*10^(options.NosClk2))*(tint);
        Q(8,8) = (options.NosClk*10^(options.NosClk2))*(tint);
    elseif bp0==9
        Q(6,6) = (options.NosClk*10^(options.NosClk2))*(tint);
        Q(7,7) = (options.NosClk*10^(options.NosClk2))*(tint);
        Q(8,8) = (options.NosClk*10^(options.NosClk2))*(tint);
        Q(9,9) = (options.NosClk*10^(options.NosClk2))*(tint);
    end
    if useGrad
        Q(options.idxGrad,options.idxGrad) = eye(2)*grdNois*tint;
    end

    F = eye(pno);

    if i == 1
        x1k = zeros(pno,1);
        x1k(1:3,1) = data.rnx.head.rec.pos';

        p1k = zeros(pno);
        p1k(1,1) = (options.IntPos*10^(options.IntPos2))^2;
        p1k(2,2) = (options.IntPos*10^(options.IntPos2))^2;
        p1k(3,3) = (options.IntPos*10^(options.IntPos2))^2;
        p1k(4,4) = (options.IntTrop*10^(options.IntTrop2))^2;
        p1k(5,5) = (options.IntClk*10^(options.IntClk2))^2;
        if bp0==6
            p1k(6,6) = (options.IntClk*10^(options.IntClk2))^2;
        elseif bp0==7
            p1k(6,6) = (options.IntClk*10^(options.IntClk2))^2;
            p1k(7,7) = (options.IntClk*10^(options.IntClk2))^2;
        elseif bp0==8
            p1k(6,6) = (options.IntClk*10^(options.IntClk2))^2;
            p1k(7,7) = (options.IntClk*10^(options.IntClk2))^2;
            p1k(8,8) = (options.IntClk*10^(options.IntClk2))^2;
        elseif bp0==9
            p1k(6,6) = (options.IntClk*10^(options.IntClk2))^2;
            p1k(7,7) = (options.IntClk*10^(options.IntClk2))^2;
            p1k(8,8) = (options.IntClk*10^(options.IntClk2))^2;
            p1k(9,9) = (options.IntClk*10^(options.IntClk2))^2;
        end
        if useGrad
            p1k(options.idxGrad,options.idxGrad) = eye(2)*grdInit^2;
        end
        if usePCV
            p1k(options.idxPCV,options.idxPCV) = eye(nPCV)*pcvInit^2;
        end
        if useIFB
            p1k(options.idxIFB,options.idxIFB) = ifbInit^2;
        end

        for u=(bp+1):pno
            p1k(u,u) = (options.IntAmb*10^(options.IntAmb2))^2;
        end
        
    else
        % states of the previous epoch mapped to the current satellites
        % (a satellite absent in the previous epoch starts from zero)
        idx = [1:bp, bp+sls];
        if stRate > 0
            % satellites of the carried state that are absent now break their arc
            inC = false(1,cn); inC(diag(pC(bp+1:end,bp+1:end))' > 0) = true;
            gone = inC; gone(sls) = false;
            brk(gone) = true;
            rs = sls(brk(sls));                 % back after a break: restart
            xC(bp+rs) = 0; pC(bp+rs,:) = 0; pC(:,bp+rs) = 0;
            inC(rs) = false;
            isSt = tint >= stRate - 0.05 || any(~inC(sls));
            x1k = xC(idx)';
            x1k(1:3) = xs(i-1,1:3)';            % linearisation point only
            p1k = pC(idx,idx);
        else
            x1k = xs(i-1,idx)';
            p1k = ps(idx,idx);
        end
        x1k = F*x1k;
        
        for k=1:sno
            snm = bp + k;
            if p1k(snm,snm)==0
                p1k(snm,snm) = (options.IntAmb*10^(options.IntAmb2))^2;
            end
        end
        
        p1k = F*p1k*F' + Q;

        %[xk,pk,kof,res,amb] = f_rkalman(sno,sls,pno,meas,x1k,p1k,sit,bp,freq,options);
    end

    % Kinematic white-noise position: no dynamic constraint between epochs.
    % The previous position is only the linearisation point.
    if whiteNoise
        p1k(1:3,:) = 0; p1k(:,1:3) = 0;
        p1k(1:3,1:3) = eye(3)*wnVar;
    end

    % Update waitbar with Kalman filter status
    if useWaitbar && mod(i, max(1, floor(rn/20))) == 0
        currentProgress = progressStart + ((i-0.5) * progressStep);
        waitbar(currentProgress, waitbarHandle, {'Please wait...' sprintf('Kalman filtering epoch %d of %d', i, rn)});
    end

    [xk,pk,kof,res,amb] = f_rkalman(sno,sls,pno,meas,x1k,p1k,sit,bp,freq,options);

    refs0 = refs;
    if doAR
        [refs,stes,sdwl,fxwl,fxll,fpos,ars] = f_ambiguity3(refs,meas,data,stes,i,sdwl,bp,sls,amb,ars,options);
        ars.pfxll = fxll;
    else
        fxwl = NaN(1,cn); fxll = NaN(1,cn); fpos = xk(1:3);
    end

    if ~isempty(fwd) && doAR
        % two-filter smoother: forward filtered (epoch i included) and
        % backward predicted (epoch i excluded) states are independent
        io = rn - i + 1;                       % epoch index of the forward run
        if isequal(fwd.s{io}(:), sls(:)) && ~isempty(fwd.x{io})
            Pf = fwd.p{io}; xf = fwd.x{io};
            G  = Pf/(Pf + p1k);                % gain of the combination
            xc = xf + G*(x1k - xf);
            Pc = Pf - G*Pf; Pc = (Pc + Pc')/2;
            ambC = amb; ambC.xk = xc; ambC.pk = Pc;
            % a reference change in this run restarts the combined state of that system
            rng5 = {1:32, 33:58, 59:94, 95:110, 111:156};
            for q=1:5
                if ~isequaln(refs0(q),refs(q))
                    cl = rng5{q};
                    arsC.hold(cl) = NaN; arsC.cand(cl) = NaN; arsC.cnt(cl) = 0; arsC.hwl(cl) = NaN;
                end
            end
            [~,~,~,~,fxlC,fposC,arsC] = f_ambiguity3(refs,meas,data,stes,i,sdwl,bp,sls,ambC,arsC,options);
            arsC.pfxll = fxlC;
            if any(~isnan(fxlC))
                cmb.fx(i,:) = fposC(:)';
                cmb.fl(i,:) = fxlC;
            end
        end
    end
    if arFb && ~isempty(ars.D)
        % constraint update D*x = nif (fixed SD ambiguities, m)
        Dk = ars.D;
        Sk = Dk*pk*Dk' + eye(size(Dk,1))*arFbStd^2;
        Kk = (pk*Dk')/Sk;
        xk = xk + Kk*(ars.nif - Dk*xk);
        pk = (eye(numel(xk)) - Kk*Dk)*pk;
        pk = (pk + pk')/2;
    end

    tfxl(i,:,1) = fxwl;
    tfxl(i,:,2) = fxll;
    fxpos(i,:) = fpos;
    if keepSt
        fst.x{i} = xk; fst.p{i} = pk; fst.s{i} = sls;
    end

    idx = [1:bp, bp+sls];
    xs(i,idx) = xk';

    ps = zeros(fs);
    ps(idx,idx) = pk;
    pks(i,:) = diag(ps)';
    if stRate > 0 && (i == 1 || isSt)
        xC = zeros(1,fs); xC(idx) = xk';
        pC = ps; iC = i; brk(:) = false; nSt = nSt + 1;
    end
    
    kofs(:,:,i) = kof(:,:,1);
    
    for rr=1:round(size(res,1)/2)
        sns = sls(rr);
        sts = (rr-1)*2 + 1;
        fns = 2*rr;
        ress(i,sns,1) = res(sts);
        ress(i,sns,2) = res(fns);
        ress(i,sns,3) = amb.res0(sts);
        ress(i,sns,4) = amb.res0(fns);
    end
    
    satno(i) = sno;
    
    if options.ProMod == 1
        data.rnx.head.rec.pos = xk(1:3)';
    end
    
    % Update waitbar with completion percentage
    if useWaitbar
        currentProgress = progressStart + (i * progressStep);
        waitbar(currentProgress, waitbarHandle, {'Modeling and filtering...' sprintf('Completed epoch %d of %d (%.2f%%)', i, rn, currentProgress*100)});
    end
end

% Receiver clock offset of every epoch (s), from the first estimated system
% clock (state column 5: X Y Z ZWD clk...). The positions refer to the true reception
% time t_GPS = t_tag - dtr, which is needed when the positions are
% interpolated to the camera events (fxpos column 4).
fxpos(:,4) = xs(:,5)/cv;
if stRate > 0 && vb
    fprintf('StateRate %g s: %d state epochs of %d\n', stRate, nSt, rn);
end

% Final waitbar update
if useWaitbar
    waitbar(progressEnd, waitbarHandle, {'Please wait...' 'Modeling and filtering completed'});
end

end