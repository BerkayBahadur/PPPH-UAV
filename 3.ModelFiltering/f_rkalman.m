function [ xk,pk,kof,res,amb ] = f_rkalman(sno,sls,pno,meas,x1k,p1k,sit,bp,freq,options)

mno = 2*sno;
% optional states (indices set in modelandfiltering)
ig = []; ip = []; ii = [];
if isfield(options,'idxGrad'), ig = options.idxGrad; end
if isfield(options,'idxPCV'),  ip = options.idxPCV;  end
if isfield(options,'idxIFB'),  ii = options.idxIFB;  end
useGrad = ~isempty(ig);
usePCV  = ~isempty(ip);

% Elevation-dependent weighting, normalised to 1 at the zenith
% options.ElvWeight : 2 (default) sigma^2 ~ a^2 + b^2/sin^2(e), with
%                       options.ElvWeightRatio = a^2/b^2 (default 2.85,
%                       fitted to post-fit phase residuals);
%                       a scalar for both code and phase, or [code phase]
%                     1 sigma^2 ~ 1/sin^2(e)   (original)
ewm = 2; ewr = 2.85;
if isfield(options,'ElvWeight') && ~isempty(options.ElvWeight), ewm = options.ElvWeight; end
if isfield(options,'ElvWeightRatio') && ~isempty(options.ElvWeightRatio), ewr = options.ElvWeightRatio; end
if isscalar(ewr), ewr = [ewr ewr]; end
if ewm == 2
    ewc = @(e) (ewr(1) + 1/sind(e)^2)/(ewr(1) + 1);
    ewp = @(e) (ewr(2) + 1/sind(e)^2)/(ewr(2) + 1);
else
    ewc = @(e) 1/sind(e)^2;
    ewp = ewc;
end
Hk = zeros(mno,pno);
Zk = zeros(mno,  1);
Ck = zeros(mno,  1);
Rk = eye(mno);
Rw = zeros(mno,  1);

for k=1:sno
    sat = meas((4*k)-3,8:10);
    rho = norm(sat - x1k(1:3,1)');
    
    Jx = (x1k(1,1) - sat(1,1))/rho;
    Jy = (x1k(2,1) - sat(1,2))/rho;
    Jz = (x1k(3,1) - sat(1,3))/rho;
    Jw = meas((4*k - 3),28);
    Jt = 1;
    Jn = 1;

    s = (2*k - 1);
    f = (2*k);
    Hk(s:f,1     ) = Jx;
    Hk(s:f,2     ) = Jy;
    Hk(s:f,3     ) = Jz;
    Hk(s:f,4     ) = Jw;
    Hk(f  ,(bp+k)) = Jn;

    if sit==1 || sit==2 || sit==3 % G R E
        Hk(s:f,5) = Jt;
        
    elseif sit==4 % C
        if sls(k)<111
            Hk(s:f,5) = Jt;
        else
            Hk(s:f,6) = Jt;
        end
        
    elseif sit==5 || sit==6 % GR GE
        if sls(k)<33
            Hk(s:f,5) = Jt;
        else
            Hk(s:f,6) = Jt;
        end

    elseif sit==7 % GC
        if sls(k)<33
            Hk(s:f,5) = Jt;
        elseif sls(k)<111
            Hk(s:f,6) = Jt;
        else
            Hk(s:f,7) = Jt;
        end

    elseif sit==8 % RE
        if sls(k)<59
            Hk(s:f,5) = Jt;
        else
            Hk(s:f,6) = Jt;
        end

    elseif sit==9 || sit==10 %RC EC
        if sls(k)<95
            Hk(s:f,5) = Jt;
        elseif sls(k)<111
            Hk(s:f,6) = Jt;
        else
            Hk(s:f,7) = Jt;
        end

    elseif sit==11 %GRE
        if sls(k)<33
            Hk(s:f,5) = Jt;
        elseif sls(k)<59
            Hk(s:f,6) = Jt;
        else
            Hk(s:f,7) = Jt;
        end

    elseif sit==12 %GRC
        if sls(k)<33
            Hk(s:f,5) = Jt;
        elseif sls(k)<59
            Hk(s:f,6) = Jt;
        elseif sls(k)<111
            Hk(s:f,7) = Jt;
        else
            Hk(s:f,8) = Jt;
        end
     elseif sit==13 %GEC
        if sls(k)<33
            Hk(s:f,5) = Jt;
        elseif sls(k)<95
            Hk(s:f,6) = Jt;
        elseif sls(k)<111
            Hk(s:f,7) = Jt;
        else
            Hk(s:f,8) = Jt;
        end

    elseif sit==14 %REC
        if sls(k)<59
            Hk(s:f,5) = Jt;
        elseif sls(k)<95
            Hk(s:f,6) = Jt;
        elseif sls(k)<111
            Hk(s:f,7) = Jt;
        else
            Hk(s:f,8) = Jt;
        end
    elseif sit==15 %GREC
        if sls(k)<33
            Hk(s:f,5) = Jt;
        elseif sls(k)<59
            Hk(s:f,6) = Jt;
        elseif sls(k)<95
            Hk(s:f,7) = Jt;
        elseif sls(k)<111
            Hk(s:f,8) = Jt;
        else
            Hk(s:f,9) = Jt;
        end
    end

    % tropospheric horizontal gradients (states bp-1: north, bp: east),
    % Chen & Herring (1997) gradient mapping function
    if useGrad
        eg = meas((4*k - 3),26); ag = meas((4*k - 3),27);   % degrees
        mg = 1/(sind(eg)*tand(eg) + 0.0032);
        Hk(s:f,ig(1)) = mg*cosd(ag);
        Hk(s:f,ig(2)) = mg*sind(ag);
    end
    % receiver PCV polynomial in the normalised zenith angle
    if usePCV
        xz = (90 - meas((4*k - 3),26))/90;
        Hk(s:f,ip) = repmat(xz.^(1:numel(ip)),2,1);
    end

    % iono-free measurement
    f1 = freq(sls(k),1); f2 = freq(sls(k),2);
    c1 = (f1^2)/(f1^2-f2^2); c2 = (f2^2)/(f1^2-f2^2);
    Zk(s,1) = c1*meas((4*k - 3),6) - c2*meas((4*k - 2),6);
    Zk(f,1) = c1*meas((4*k - 1),6) - c2*meas((4*k    ),6);
    % iono-free corrections for code and phase observations
    p1c = (meas((4*k - 3),7));
    p2c = (meas((4*k - 2),7));
    l1c = (meas((4*k - 1),7));
    l2c = (meas((4*k    ),7));
    pc = c1*p1c - c2*p2c;
    lc = c1*l1c - c2*l2c;

    if sit==1 || sit==2 || sit==3 % G R E
        Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(5));
        Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(5)) + (Jn*x1k(bp+k));

    elseif sit==4 % C
        if sls(k)<111
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(5));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(5)) + (Jn*x1k(bp+k));
        else
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(6));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(6)) + (Jn*x1k(bp+k));
        end
        
    elseif sit==5 || sit==6 % GR GE
        if sls(k)<33
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(5));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(5)) + (Jn*x1k(bp+k));
        else
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(6));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(6)) + (Jn*x1k(bp+k));
        end

    elseif sit==7 % GC
        if sls(k)<33
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(5));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(5)) + (Jn*x1k(bp+k));
        elseif sls(k)<111
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(6));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(6)) + (Jn*x1k(bp+k));
        else
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(7));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(7)) + (Jn*x1k(bp+k));
        end

    elseif sit==8 % RE
        if sls(k)<59
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(5));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(5)) + (Jn*x1k(bp+k));
        else
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(6));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(6)) + (Jn*x1k(bp+k));
        end

    elseif sit==9 || sit==10 %RC EC
        if sls(k)<95
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(5));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(5)) + (Jn*x1k(bp+k));
        elseif sls(k)<111
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(6));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(6)) + (Jn*x1k(bp+k));
        else
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(7));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(7)) + (Jn*x1k(bp+k));
        end

    elseif sit==11 %GRE
        if sls(k)<33
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(5));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(5)) + (Jn*x1k(bp+k));
        elseif sls(k)<59
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(6));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(6)) + (Jn*x1k(bp+k));
        else
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(7));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(7)) + (Jn*x1k(bp+k));
        end

    elseif sit==12 %GRC
        if sls(k)<33
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(5));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(5)) + (Jn*x1k(bp+k));
        elseif sls(k)<59
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(6));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(6)) + (Jn*x1k(bp+k));
        elseif sls(k)<111
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(7));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(7)) + (Jn*x1k(bp+k));
        else
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(8));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(8)) + (Jn*x1k(bp+k));
        end
     elseif sit==13 %GEC
        if sls(k)<33
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(5));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(5)) + (Jn*x1k(bp+k));
        elseif sls(k)<95
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(6));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(6)) + (Jn*x1k(bp+k));
        elseif sls(k)<111
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(7));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(7)) + (Jn*x1k(bp+k));
        else
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(8));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(8)) + (Jn*x1k(bp+k));
        end

    elseif sit==14 %REC
        if sls(k)<59
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(5));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(5)) + (Jn*x1k(bp+k));
        elseif sls(k)<95
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(6));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(6)) + (Jn*x1k(bp+k));
        elseif sls(k)<111
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(7));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(7)) + (Jn*x1k(bp+k));
        else
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(8));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(8)) + (Jn*x1k(bp+k));
        end
    elseif sit==15 %GREC
        if sls(k)<33
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(5));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(5)) + (Jn*x1k(bp+k));
        elseif sls(k)<59
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(6));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(6)) + (Jn*x1k(bp+k));
        elseif sls(k)<95
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(7));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(7)) + (Jn*x1k(bp+k));
        elseif sls(k)<111
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(8));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(8)) + (Jn*x1k(bp+k));
        else
            Ck(s,1) = rho + pc + (Jw*x1k(4)) + (Jt*x1k(9));
            Ck(f,1) = rho + lc + (Jw*x1k(4)) + (Jt*x1k(9)) + (Jn*x1k(bp+k));
        end
    end

    io = [ig ip];
    if ~isempty(io)
        gd = Hk(s,io)*x1k(io);
        Ck(s,1) = Ck(s,1) + gd;
        Ck(f,1) = Ck(f,1) + gd;
    end
    % GLONASS inter-frequency code bias, linear in the frequency channel
    % (code only); channel from the L1 frequency 1602 + k*0.5625 MHz
    if ~isempty(ii) && sls(k)>32 && sls(k)<59
        ch = round((freq(sls(k),1) - 1602e6)/0.5625e6);
        Hk(s,ii) = ch;
        Ck(s,1) = Ck(s,1) + ch*x1k(ii);
    end

    % for ambiguity resolution
    Rw(s,1) = rho + pc;
    Rw(f,1) = rho + lc;
    
    ab1 = (f1^2)/(f1^2 - f2^2);
    ab2 = (f2^2)/(f1^2 - f2^2);
    elv = meas((4*k - 1),26);
    if sls(k)<33
        kp = options.vrt.gps.p; 
        kl = options.vrt.gps.l;
        
    elseif sls(k)<59
        kp = options.vrt.glo.p; 
        kl = options.vrt.glo.l;

    elseif sls(k)<95
        kp = options.vrt.gal.p;
        kl = options.vrt.gal.l;

    else
        % BeiDou; GEO satellites (C01-C05, C59-C61) get the factor
        % options.vrt.bds.geo (default 10) for code and phase
        if any(sls(k) == [95 96 97 98 99 153 154 155])
            kp = 10;
            if isfield(options.vrt.bds,'geo') && ~isempty(options.vrt.bds.geo), kp = options.vrt.bds.geo; end
            kl = kp;
        else
            kp = options.vrt.bds.p;
            kl = options.vrt.bds.l;
        end
    end

    % variance of the iono-free combination: (a1^2 + a2^2) * sigma^2
    code_var = ((options.CodeStd *kp)^2)*(ab1^2+ab2^2);
    phas_var = ((options.PhaseStd*kl)^2)*(ab1^2+ab2^2);
    
    Rk(s,s) = code_var*ewc(elv);
    Rk(f,f) = phas_var*ewp(elv);
end

% Safeguard: an observation or model value that is NaN (normally removed in
% modelandfiltering) is neutralised instead of deleted, so that the rows
% keep their order (odd code, even phase, satellite k in rows 2k-1:2k), as
% the residual output and the ambiguity resolution assume.
bad = isnan(Zk) | isnan(Ck) | any(isnan(Hk),2);
if any(bad)
    Zk(bad) = 0; Ck(bad) = 0; Rw(bad) = 0;
    Hk(bad,:) = 0;
    Rk(bad,:) = 0; Rk(:,bad) = 0;
    % zero innovation and zero design row: the row has no influence; a
    % variance of (100 m)^2 keeps Sk well conditioned (1e10 made it
    % numerically singular)
    Rk(bad,bad) = 1e4*eye(sum(bad));
end

% Robust Kalman filter with the IGG III equivalent variance function
% (Bahadur & Nohutcu 2021, Measurement 173:108596; Guo & Zhang 2014): in
% each iteration only the observation with the largest standardized
% residual is re-weighted, R_i <- gamma_i*R_i, until none exceeds k0.
%
% options.Robust : 1 (default) sequential IGG III with the w-test:
%                    e  = R*Qv^-1*v (a-posteriori residuals),
%                    Qe = R*Qv^-1*R,  w_i = (Qv^-1*v)_i / sqrt((Qv^-1)_ii)
%                  (numerically stable, accounts for the correlation of the
%                  innovations through the common P-). Observations with a
%                  redundancy number r_i = R_ii*(Qv^-1)_ii < 0.05 are not
%                  tested (e.g. the phase of a newly initialised ambiguity).
%                  The inflation factor of an observation is always taken
%                  relative to its original variance and never decreases
%                  (it is not multiplied up when the observation is selected
%                  again).
%                  2 original implementation (unit-weight variance from the
%                  innovations, stop on change of the standardized residuals)
%                  0 standard Kalman filter (no re-weighting)
% options.RobS0  : 1 (default) unit-weight standard deviation estimated per
%                  epoch and separately for code and phase, robustly
%                  (MAD: 1.4826*median|w|), before any re-weighting
%                  0 a-priori (sigma0 = 1)
% options.RobK0, options.RobK1 : IGG III thresholds (default 2.5 and 4.5;
%                  k0 near the critical value of the w-test, k1 rejects
%                  statistically certain outliers)
rmode = 1;
if isfield(options,'Robust') && ~isempty(options.Robust), rmode = options.Robust; end
s0mode = 1;
if isfield(options,'RobS0') && ~isempty(options.RobS0), s0mode = options.RobS0; end
k0 = 2.5; k1 = 4.5;
if rmode == 2, k1 = 8; end                 % original thresholds
if isfield(options,'RobK0') && ~isempty(options.RobK0), k0 = options.RobK0; end
if isfield(options,'RobK1') && ~isempty(options.RobK1), k1 = options.RobK1; end

nob  = size(Zk,1);
R0   = diag(Rk);                        % original variances
G    = ones(nob,1);                     % inflation factors (>= 1)
isph = mod((1:nob)',2) == 0;            % even rows: phase, odd rows: code
sig  = ones(nob,1);                     % unit-weight std per observation type
maxit = 50;

sres0 = zeros(nob,1);
nt = 0;
% Sk combines variances from ~1e-6 m^2 (phase) to ~1e10 m^2 (a newly
% initialised clock state), so MATLAB may report it as nearly singular at
% such epochs; the solution is not affected (the common clock part is
% resolved by the LU pivoting), so the warning is suppressed here only
wst = warning('off','MATLAB:nearlySingularMatrix');
wcl = onCleanup(@() warning(wst));
while 1
    nt = nt + 1;
    Vk   = Zk - Ck;
    Sk = (Hk*p1k*Hk') + Rk;
    Kk = ((p1k*Hk'))/(Sk);
    Qvi = inv(Sk);

    DD = pinv(Hk'*Hk);
    kof = DD(1:bp,1:bp);

    dx   = Kk*Vk;
    xk = x1k + dx;
    tnk = (eye(pno) - Kk*Hk);
    pk = tnk*p1k*tnk' + Kk*Rk*Kk';

    res  = (Ck + (Hk*dx)) - Zk;
    vres = Rk - (Hk*pk*Hk');
    if nt == 1, res0 = res; end           % before any robust re-weighting

    if rmode == 0
        break
    elseif rmode == 2
        % ---- original implementation
        s0 = (Vk'*(Sk\Vk))/(size(Vk,1));
        sres = abs(res)./sqrt(s0.*abs(diag(vres)));
        dres = abs(sres - sres0);
        if any(dres>0.5)
            mm = find(sres == max(sres));
            if sres(mm,1)>k1
                sm = 1*10^-10;
                Rk(mm,mm) = Rk(mm,mm)/sm;
            elseif sres(mm,1)>k0
                hp = abs(sres(mm,1));
                sm = (k0/hp)*((k1 - hp)/(k1 - k0))^2;
                Rk(mm,mm) = Rk(mm,mm)/sm;
            end
            sres0 = sres;
        else
            break
        end
    else
        % ---- sequential IGG III with the w-test
        dq  = diag(Qvi);
        rr  = diag(Rk).*dq;                     % redundancy numbers
        ok  = rr >= 0.05 & dq > 0 & ~bad;
        w   = zeros(nob,1);
        w(ok) = abs(Qvi(ok,:)*Vk)./sqrt(dq(ok));
        if nt == 1
            % unit-weight std per observation type, fixed for the epoch
            % (estimated before any re-weighting; re-estimating it after each
            % down-weighting would shrink it and make the iteration cascade)
            if s0mode == 1
                for tp = [false true]
                    sel = ok & (isph == tp);
                    if sum(sel) >= 5
                        sig(isph == tp) = max(1.4826*median(w(sel)), 1e-3);
                    end
                end
            end
            maxit = min(maxit, max(1, floor(sum(rr(ok)))));
        end
        ws = w./sig;
        % candidates: largest standardized residual whose inflation would grow
        [wsrt,ord] = sort(ws,'descend');
        mm = [];
        for q = 1:numel(ord)
            if wsrt(q) <= k0, break, end
            j = ord(q);
            if wsrt(q) > k1
                gnew = 1e10;                    % rejection
            else
                gnew = (wsrt(q)/k0)*((k1 - k0)/(k1 - wsrt(q)))^2;
            end
            if gnew > G(j)*(1 + 1e-6)
                mm = j; break
            end
        end
        if isempty(mm) || nt > maxit
            break
        end
        G(mm) = gnew;
        if gnew >= 1e10
            % rejection: a variance of (100 m)^2 removes the observation
            % without making Qv numerically singular
            Rk(mm,mm) = max(R0(mm), 1e4);
        else
            Rk(mm,mm) = R0(mm)*G(mm);
        end
    end
end

res(bad) = NaN; res0(bad) = NaN;
amb.res0 = res0;

amb.hk = Hk;
amb.rk = Rk;
amb.vk = Zk - (Rw + (Hk(:,4:bp)*xk(4:bp)));
amb.xk = xk;
amb.pk = pk;
amb.x1 = x1k;

end