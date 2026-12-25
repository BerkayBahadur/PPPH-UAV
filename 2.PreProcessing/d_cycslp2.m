function [data] = d_cycslp2(data,options)
% D_CYCSLP2  Cycle-slip detection with persistence check and Doppler aid,
% and repair of slips whose size is determined unambiguously.
%
% Detection. An epoch i of an arc is a slip if
%   (a) geometry-free (GF, m) or Melbourne-Wubbena (MW, cycles) jumps
%       between epoch i-1 and i by more than the thresholds of d_cycslp
%       AND the jump persists: the median over the next w epochs differs
%       from the median over the previous w epochs by more than the same
%       threshold (w = 1 s of data). A single-epoch spike, which returns at
%       the next epoch, is an outlier and not a slip; it is left to the
%       robust Kalman filter instead of breaking the arc;
%   or
%   (b) the phase change of either frequency differs from the change
%       predicted by the Doppler observations, |dL - D*dt| > 0.75 cycle,
%       while the neighbouring epochs agree (|r| < 0.35 cycle). This finds
%       the slip pairs to which GF and MW are both insensitive, e.g. (9,7),
%       (5,4), (4,3) cycles on GPS L1/L2;
%   or
%   (c) the Doppler residual of a frequency is > 0.35 cycle and the size
%       test below (Doppler + GF + MW) fixes a jump of half-cycle
%       multiples. This finds half-cycle slips at low elevation, where
%       lambda1/2 (~9.5 cm) is below the GF threshold (up to 10 cm), and
%       (0.5,0.5) slips, to which GF (~3 cm) and MW (0) are insensitive.
% Doppler tests are used only when the Doppler of the selected signal
% exists and the interval is <= 5 s. The Doppler residual is taken
% relative to the median residual of all satellites at that epoch, which
% removes the receiver-clock part common to all of them.
%
% Repair (options.CSRepair). A slip is repaired instead of breaking the
% arc when its size (n1,n2), in half cycles, is fixed by three independent
% tests:
%   - Doppler: n_j = round(2*r_j)/2 with |r_j - n_j| < 0.15 cycle on both
%     frequencies, and |r| < 0.2 cycle at the epochs before and after;
%   - GF: the persistent GF step equals n1*lambda1 - n2*lambda2 within 3 cm
%     (a wrong half cycle on either frequency changes it by >= 9 cm);
%   - MW: the persistent MW step equals n1 - n2 within 1 cycle.
% Half-cycle slips are typical for receivers (e.g. u-blox GLONASS) that
% flag the half-cycle ambiguity as unresolved (LLI bit 1) and shift the
% phase by 0.5 cycle once it is resolved. If the receiver reports the
% half-cycle status (LLI bit 1 is set somewhere for that signal), a
% half-cycle jump is repaired only at an epoch where that status changes;
% elsewhere it breaks the arc. After the repairs of an arc, the
% epochs whose half-cycle ambiguity is resolved (LLI bit 1 clear) must
% carry a whole-cycle repair; if they carry a half cycle (the arc started
% unresolved), the whole arc is shifted by 0.5 cycle so that its ambiguity
% stays an integer for ambiguity resolution.
%   options.CSRepair: 0 no repair (every slip breaks the arc)
%                     1 repair half-cycle slips only (|n| = 0.5 on one or
%                       both frequencies, both |n| <= 0.5)
%                     2 (default) repair half-cycle and integer slips
%                   a 1x4 vector [GPS GLONASS Galileo BeiDou] sets it per system
% Loss-of-lock indicators alone do not mark slips: for u-blox receivers
% they are set frequently without a slip.

if nargin<2, options = struct; end
rep = 2;
if isfield(options,'CSRepair') && ~isempty(options.CSRepair), rep = options.CSRepair; end
if isscalar(rep), rep = repmat(rep,1,4); end
repAll = rep;

[arc] = d_arcs(data);
sn = size(data.rnx.pob,2);
ep = data.rnx.obs.ep;
ne = numel(ep);

c   = 299792458;% m/s
int = data.rnx.head.time.int;
if int<=1
    bgf = 0.05;
elseif int<=20
    bgf = 0.1/20*int + 0.05;
elseif int<=60
    bgf = 0.15;
elseif int<=100
    bgf = 0.25;
else
    bgf = 0.35;
end
if int<=1
    bmw = 2.5;
elseif int<=20
    bmw  = 2.5/20*int + 2.5;
elseif int<=60
    bmw = 5.0;
else
    bmw  = 7.5;
end
w = max(1, round(1/int));              % persistence window (1 s)
useDop = int <= 5;
hasLLI = isfield(data.rnx,'lli');

frqs = data.freq; wavl = data.wavl;
fld  = {'gps','glo','gal','bds'};
offs = [0 32 58 94];
nslp = zeros(1,6);   % GF/MW, Doppler, half-cycle (Doppler+GF), arcs broken, repaired half, repaired integer
narcfix = 0;

% Doppler residuals of both phases (m) and half-cycle LLI flags of all
% satellites
RDm = NaN(ne,sn,2); HCF = false(ne,sn,2); HASH = false(1,sn);
for k=1:sn
    if isempty(arc{k}) || ~isfield(data.rnx,'sig') || isempty(data.rnx.sig{k,2}), continue, end
    s = 1 + (k>32) + (k>58) + (k>94);
    prn = k - offs(s);
    obs = data.rnx.obs.(fld{s});
    sq  = data.rnx.head.seq.(fld{s});
    for j=1:2
        lc = data.rnx.sig{k,2*j};
        if useDop
            ix = find(strcmp(sq,['D' lc(2:end)]),1);
            if ~isempty(ix) && ix<=size(obs,3)
                D  = obs(:,prn,ix);
                Lm = data.rnx.sob(:,k,2*j);
                RDm(2:end,k,j) = diff(Lm) + wavl(k,j)*(D(1:end-1)+D(2:end))/2.*diff(ep);
            end
        end
        if hasLLI
            ix = find(strcmp(sq,lc),1);
            L = data.rnx.lli.(fld{s});
            if ~isempty(ix) && ix<=size(L,3) && prn<=size(L,2)
                HCF(:,k,j) = bitand(L(:,prn,ix),2)>0; HASH(k) = true;
            end
        end
    end
end
% Common part of the Doppler residuals of an epoch (m). Some receivers
% (e.g. BX40C) measure Doppler and carrier phase with receiver-clock
% behaviour that differs from epoch to epoch by several cm, the same for
% all satellites and signals; per satellite this looks like phase jumps
% of up to 0.5 cycle. The median over all signals of the epoch (>= 4
% satellites) removes it; a slip on a few satellites does not move it.
nv = sum(any(~isnan(RDm),3),2);
cmd = median(reshape(RDm,ne,[]),2,'omitnan');
cmd(nv<4 | isnan(cmd)) = 0;
RDm = RDm - cmd;

for k=1:sn
    karc = arc{k};
    if isempty(karc), continue, end
    rep = repAll(1 + (k>32) + (k>58) + (k>94));
    f1 = frqs(k,1); f2 = frqs(k,2);
    lam = wavl(k,1:2);
    gfc = data.rnx.sob(:,k,2) - data.rnx.sob(:,k,4);
    lwl = (data.rnx.sob(:,k,2).*f1 - data.rnx.sob(:,k,4).*f2)./(f1-f2);
    pnl = (data.rnx.sob(:,k,1).*f1 + data.rnx.sob(:,k,3).*f2)./(f1+f2);
    mwc = (lwl - pnl)./(c/(f1-f2));

    % Doppler residuals of both phases (cycles) and half-cycle LLI flags
    rd  = squeeze(RDm(:,k,:))./lam;
    hcf = squeeze(HCF(:,k,:)); hasH = HASH(k);

    hasHj = any(hcf,1);                % receiver reports half-cycle status
    sh = zeros(ne,2);                  % repair applied to each epoch (cycles)
    for a0=1:size(karc,1)
        st = karc(a0,1); fn = karc(a0,2);
        ss = st;                       % start of the current sub-arc
        for i=st+1:fn
            if i==ss, continue, end    % first epoch after a broken slip
            elk = data.sat.lcl(i,k,2);
            if elk>15, tgf = bgf; else, tgf = (-1/15*elk + 2)*bgf; end
            if elk>20, tmw = bmw; else, tmw = (-0.1*elk + 3)*bmw; end
            b = max(ss,i-w):i-1; a = i:min(fn,i+w-1);

            % (a) GF / MW jump that persists
            slp = false; pgf = NaN; pmw = NaN;
            cgf = gfc(i) - gfc(i-1);
            cmw = mwc(i) - mwc(i-1);
            if abs(cgf)>tgf || abs(cmw)>tmw
                pgf = median(gfc(a),'omitnan') - median(gfc(b),'omitnan');
                pmw = median(mwc(a),'omitnan') - median(mwc(b),'omitnan');
                slp = abs(pgf)>tgf || abs(pmw)>tmw;
                if slp, nslp(1) = nslp(1) + 1; end
            end

            % (b) Doppler, integer-size jump
            dq = i>ss+1 && i<fn && ~any(isnan(rd(i-1:i+1,1))) && ~any(isnan(rd(i-1:i+1,2)));
            if ~slp && i<fn
                for j=1:2
                    if abs(rd(i,j))>0.75 && abs(rd(i-1,j))<0.35 && abs(rd(i+1,j))<0.35
                        slp = true; nslp(2) = nslp(2) + 1;
                        break
                    end
                end
            end

            % repair test (Doppler + GF + MW)
            % size of the jump fixed by Doppler + GF + MW (also with repair off)
            fix = false;
            if dq && (slp || any(abs(rd(i,:))>0.35))
                n = round(2*rd(i,:))/2;
                det = all(abs(rd(i,:)-n)<0.15) && any(n~=0) && ...
                      all(abs(rd(i-1,:))<0.2) && all(abs(rd(i+1,:))<0.2);
                if det
                    if isnan(pgf)
                        pgf = median(gfc(a),'omitnan') - median(gfc(b),'omitnan');
                        pmw = median(mwc(a),'omitnan') - median(mwc(b),'omitnan');
                    end
                    det = abs(pgf - (n(1)*lam(1) - n(2)*lam(2))) < 0.03 && ...
                          abs(pmw - (n(1) - n(2))) < 1.0;
                end
                if det && ~slp, slp = true; nslp(3) = nslp(3) + 1; end
                fix = det && rep>0;
                if fix && rep==1, fix = all(abs(n)<=0.5); end
                % a half-cycle jump is repaired only where the receiver
                % changes the half-cycle status of that frequency (when it
                % reports one); an unexplained half cycle breaks the arc
                for j=1:2
                    if fix && mod(n(j),1)~=0 && hasHj(j)
                        fix = hcf(i-1,j) ~= hcf(i,j);
                    end
                end
            end

            if fix
                for j=1:2
                    data.rnx.sob(i:fn,k,2*j) = data.rnx.sob(i:fn,k,2*j) - n(j)*lam(j);
                end
                gfc(i:fn) = gfc(i:fn) - (n(1)*lam(1) - n(2)*lam(2));
                mwc(i:fn) = mwc(i:fn) - (n(1) - n(2));
                rd(i,:)   = rd(i,:) - n;
                sh(i:fn,:) = sh(i:fn,:) - n;
                if any(mod(n,1)~=0), nslp(5) = nslp(5) + 1; else, nslp(6) = nslp(6) + 1; end
            elseif slp
                data.rnx.pob(i,k) = 0;
                nslp(4) = nslp(4) + 1;
                [data,sh,narcfix] = halfcheck(data,k,ss,i-1,sh,hcf,hasH,lam,narcfix);
                ss = i + 1;
            end
        end
        if ss<=fn
            [data,sh,narcfix] = halfcheck(data,k,ss,fn,sh,hcf,hasH,lam,narcfix);
        end
    end
end
if isfield(options,'Verbose') && ~isempty(options.Verbose) && options.Verbose == 0, return, end
fprintf('Cycle slips: %d detected (GF/MW %d, Doppler %d, half-cycle %d): %d repaired (half-cycle %d, integer %d), %d arcs broken, %d arcs shifted by 0.5 cycle\n', ...
    sum(nslp(1:3)), nslp(1), nslp(2), nslp(3), nslp(5)+nslp(6), nslp(5), nslp(6), nslp(4), narcfix);
end

function [data,sh,narcfix] = halfcheck(data,k,s0,s1,sh,hcf,hasH,lam,narcfix)
% the epochs with resolved half-cycle ambiguity must carry whole-cycle repairs
if ~hasH || s1<s0, return, end
for j=1:2
    rs = s0 - 1 + find(~hcf(s0:s1,j) & data.rnx.pob(s0:s1,k)==1);
    if isempty(rs), continue, end
    fr = abs(mod(sh(rs,j),1) - 0.5) < 0.01;     % half-cycle repair carried
    if all(fr)
        data.rnx.sob(s0:s1,k,2*j) = data.rnx.sob(s0:s1,k,2*j) - 0.5*lam(j);
        if any(diff(sh(s0:s1,j))~=0), narcfix = narcfix + 1; end
        sh(s0:s1,j) = sh(s0:s1,j) - 0.5;
    end
end
end
